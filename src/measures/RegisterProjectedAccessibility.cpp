#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "MeasureCommon.hpp"
#include "pilots/measures/MeasureRegistry.hpp"
#include "pilots/util/AtomicFile.hpp"

namespace pilots {
namespace {

namespace fs = std::filesystem;
using measure_ext::Axis1D;
using Point = std::array<double, 3>;
using Cell = std::array<int, 3>;
constexpr const char* measure_type = "projected_accessibility";

[[noreturn]] void fail(const std::string& message) {
  throw std::runtime_error(std::string(measure_type) + ": " + message);
}

void check_box(const Box& b, const Box& reference) {
  b.validate();
  if (b.xy != 0 || b.xz != 0 || b.yz != 0 ||
      b.xlo != reference.xlo || b.xhi != reference.xhi ||
      b.ylo != reference.ylo || b.yhi != reference.yhi ||
      b.zlo != reference.zlo || b.zhi != reference.zhi)
    fail("requires a fixed orthogonal box with zero tilt and unchanged bounds");
}

struct Options {
  int u, v, w;
  std::uint32_t nu, nv, trials, seed;
  double cutoff;
  std::int64_t start, end;
};

Options read_options(const IniConfig& cfg, const std::string& section) {
  cfg.require_unique_keys(section);
  const std::vector<std::string> keys = {
    "enabled", "type", "group", "topo_group", "combine", "axis_u", "axis_v",
    "n_u_bins", "n_v_bins", "cutoff", "seed", "samples_per_cell",
    "frame_start", "frame_end", "output_dir", "output"
  };
  for (const auto& entry : cfg.section(section))
    if (std::find(keys.begin(), keys.end(), entry.first) == keys.end())
      fail("unknown key '" + entry.first + "'");

  const auto integer = [&](const std::string& key, int min) {
    const auto n = cfg.get_int64(section, key);
    if (n < min || n > std::numeric_limits<std::uint32_t>::max())
      fail(key + " must be in [" + std::to_string(min) + ", 4294967295]");
    return static_cast<std::uint32_t>(n);
  };
  Options opt{};
  opt.u = static_cast<int>(measure_ext::parse_axis1d(cfg.get_string(section, "axis_u")));
  opt.v = static_cast<int>(measure_ext::parse_axis1d(cfg.get_string(section, "axis_v")));
  if (opt.u == opt.v) fail("axis_u and axis_v must be distinct");
  opt.w = 3 - opt.u - opt.v;
  opt.nu = integer("n_u_bins", 1);
  opt.nv = integer("n_v_bins", 1);
  opt.trials = integer("samples_per_cell", 1);
  opt.seed = integer("seed", 0);
  if (std::uint64_t(opt.nu) * opt.nv > std::numeric_limits<std::uint64_t>::max() / opt.trials)
    fail("n_u_bins * n_v_bins * samples_per_cell would overflow");
  opt.cutoff = cfg.get_double(section, "cutoff");
  if (!(opt.cutoff > 0) || !std::isnormal(opt.cutoff * opt.cutoff))
    fail("cutoff must be finite and positive with a representable squared distance");
  opt.start = cfg.get_int64(section, "frame_start", 0);
  opt.end = cfg.get_int64(section, "frame_end", -1);
  if (opt.start < 0 || (opt.end != -1 && opt.end < opt.start))
    fail("frame_start must be >= 0 and frame_end must be -1 or >= frame_start");
  return opt;
}

// All positions are relative to the box origin. Reduce far unwrapped
// coordinates before subtracting the origin so its offset is not lost.
double relative_position(double x, double lo, double length) {
  if (!std::isfinite(x)) fail("nonfinite selected coordinate");
  double d = x - lo;
  if (d >= 0 && d < length) return d;
  d = std::remainder(std::remainder(x, length) - std::remainder(lo, length), length);
  return d < 0 ? d + length : d;
}

// The spatial grid is independent of the output projection. Cap its size
// even for tiny cutoffs. A cell is wider than the cutoff (with a rounding
// margin), unless the whole axis is a single cell.
class CenterGrid {
public:
  CenterGrid(const Box& box, double cutoff, std::size_t n)
      : length_{box.lx(), box.ly(), box.lz()}, cutoff2_(cutoff * cutoff),
        centers_(n), next_(n) {
    for (int a = 0; a < 3; ++a) {
      const double count = length_[a] / cutoff * (1 - 1e-12);
      dims_[a] = static_cast<int>(std::clamp(count, 1.0, 64.0));
    }
    head_.resize(dims_[0] * dims_[1] * dims_[2]);
  }

  void rebuild(const Frame& frame, SelectionView sel) {
    std::fill(head_.begin(), head_.end(), centers_.size());
    for (std::size_t j = 0; j < sel.size(); ++j) {
      const auto pos = measure_ext::atom_vec3(frame, sel.idx[j]);
      centers_[j] = {relative_position(pos.x, frame.box.xlo, length_[0]),
                     relative_position(pos.y, frame.box.ylo, length_[1]),
                     relative_position(pos.z, frame.box.zlo, length_[2])};
      auto& head = head_[index(cell(centers_[j]))];
      next_[j] = head;
      head = j;
    }
  }

  bool accessible(const Point& p) const {
    const Cell c = cell(p);
    // Visit the containing cell first. For one or two cells on an axis
    // each periodic neighbor occurs only once.
    std::array<Cell, 3> neighbors;
    for (int a = 0; a < 3; ++a)
      neighbors[a] = {c[a], c[a] + 1 == dims_[a] ? 0 : c[a] + 1,
                     c[a] == 0 ? dims_[a] - 1 : c[a] - 1};
    for (int x = 0; x < std::min(3, dims_[0]); ++x)
      for (int y = 0; y < std::min(3, dims_[1]); ++y)
        for (int z = 0; z < std::min(3, dims_[2]); ++z) {
          const int bin = index({neighbors[0][x], neighbors[1][y], neighbors[2][z]});
          for (auto j = head_[bin]; j != centers_.size(); j = next_[j]) {
            double r2 = 0;
            for (int a = 0; a < 3; ++a) {
              const double d = std::abs(p[a] - centers_[j][a]);
              const double distance = std::min(d, length_[a] - d);
              r2 += distance * distance;
            }
            if (r2 < cutoff2_) return false;
          }
        }
    return true;
  }

private:
  Cell cell(const Point& p) const {
    Cell result;
    for (int a = 0; a < 3; ++a)
      result[a] = std::min(int(p[a] / length_[a] * dims_[a]), dims_[a] - 1);
    return result;
  }

  int index(const Cell& c) const {
    return (c[0] * dims_[1] + c[1]) * dims_[2] + c[2];
  }

  Point length_;
  double cutoff2_;
  Cell dims_;
  std::vector<Point> centers_;
  std::vector<std::size_t> next_, head_;
};

class ProjectedAccessibility final : public IMeasure {
public:
  ProjectedAccessibility(std::string instance, fs::path out, SelectionView sel,
                         Options opt, const Box& box, bool dry_run)
      : instance_(std::move(instance)), output_(std::move(out)), tmp_(util::make_tmp_path(output_)),
        sel_(sel), opt_(opt), box_(box), grid_(box, opt.cutoff, sel.size()), dry_run_(dry_run) {}

  ~ProjectedAccessibility() override {
    if (has_tmp_) {
      if (stream_.is_open()) stream_.close();
      std::error_code ignored;
      fs::remove(tmp_, ignored);
    }
  }

  std::string type() const override { return measure_type; }
  std::string instance_name() const override { return instance_; }

  output::MeasureDescriptor describe() const override {
    output::MeasureDescriptor md;
    md.instance = instance_;
    md.type = type();
    md.selection = std::string(sel_.name);
    md.n_selected = sel_.size();
    const auto axis = [](int a) { return measure_ext::axis1d_name(static_cast<Axis1D>(a)); };
    md.params = {
      {"axis_u", axis(opt_.u)}, {"axis_v", axis(opt_.v)}, {"axis_w", axis(opt_.w)},
      {"n_u_bins", std::to_string(opt_.nu)}, {"n_v_bins", std::to_string(opt_.nv)},
      {"samples_per_cell", std::to_string(opt_.trials)}, {"seed", std::to_string(opt_.seed)},
      {"cutoff", measure_ext::dstr(opt_.cutoff)}, {"length_unit", "angstrom"},
      {"algorithm", "mt19937(seed) restarted each frame, (draw + 0.5) / 2^32, u_bin,v_bin,trial,u,v,w"},
      {"support", "uniform in each zero-based fractional u,v cell and full w depth"},
      {"exclusion", "minimum-image distance to any selected center < cutoff"},
      {"periodic_boundaries", "pp pp pp"},
      {"xlo", measure_ext::dstr(box_.xlo)}, {"xhi", measure_ext::dstr(box_.xhi)},
      {"ylo", measure_ext::dstr(box_.ylo)}, {"yhi", measure_ext::dstr(box_.yhi)},
      {"zlo", measure_ext::dstr(box_.zlo)}, {"zhi", measure_ext::dstr(box_.zhi)},
      {"frame_start", std::to_string(opt_.start)}, {"frame_end", std::to_string(opt_.end)}
    };
    output::OutputFileDescriptor file;
    file.path = output_.string();
    file.x_axis = "timestep";
    file.x_unit = "timesteps";
    file.columns = {"timestep", "u_bin", "v_bin", "n_access", "n_trials"};
    md.outputs.push_back(std::move(file));
    return md;
  }

  void on_start(const Frame& first) override {
    if (dry_run_) {
      grid_.rebuild(first, sel_);
      return;
    }
    if (fs::exists(tmp_)) fail("temporary file already exists: " + tmp_.string());
    stream_.open(tmp_);
    if (!stream_) fail("cannot open " + tmp_.string());
    has_tmp_ = true;
    stream_ << "# timestep u_bin v_bin n_access n_trials\n";
  }

  void on_frame(const Frame& frame, std::size_t frame_index) override {
    check_box(frame.box, box_);
    if (frame_index < static_cast<std::uint64_t>(opt_.start) ||
        (opt_.end >= 0 && frame_index > static_cast<std::uint64_t>(opt_.end))) return;
    grid_.rebuild(frame, sel_);
    const Point length{box_.lx(), box_.ly(), box_.lz()};
    // Common integration points across frames. Use raw engine words so
    // the uniform conversion is independent of the C++ standard library.
    std::mt19937 random(opt_.seed);
    const auto uniform = [&]() { return (static_cast<double>(random()) + 0.5) / 4294967296.0; };
    for (std::uint32_t i = 0; i < opt_.nu; ++i) {
      for (std::uint32_t j = 0; j < opt_.nv; ++j) {
        std::uint32_t count = 0;
        for (std::uint32_t t = 0; t < opt_.trials; ++t) {
          Point p;
          p[opt_.u] = (i + uniform()) / opt_.nu * length[opt_.u];
          p[opt_.v] = (j + uniform()) / opt_.nv * length[opt_.v];
          p[opt_.w] = uniform() * length[opt_.w];
          if (grid_.accessible(p)) ++count;
        }
        stream_ << frame.timestep << ' ' << i << ' ' << j << ' ' << count << ' ' << opt_.trials << '\n';
      }
    }
    if (!stream_) fail("write failed: " + tmp_.string());
    last_index_ = frame_index;
  }

  void flush_partial() override {
    if (stream_.is_open() && !stream_.flush()) fail("flush failed: " + tmp_.string());
  }

  void finalize() override {
    if (!last_index_ || (opt_.end >= 0 && *last_index_ != static_cast<std::uint64_t>(opt_.end)))
      fail("trajectory does not cover the requested frame window");
    stream_.close();
    if (!stream_) fail("close failed: " + tmp_.string());
    fs::rename(tmp_, output_);
    has_tmp_ = false;
  }

private:
  std::string instance_;
  fs::path output_, tmp_;
  SelectionView sel_;
  Options opt_;
  Box box_;
  CenterGrid grid_;
  bool dry_run_, has_tmp_ = false;
  std::optional<std::size_t> last_index_;
  std::ofstream stream_;
};

MeasureCapabilities caps(const IniConfig& cfg, const std::string& section,
                         const std::string&, const MeasureBuildEnv&) {
  // Both readers enforce fully periodic cells and convert lengths to angstrom.
  const auto format = cfg.get_string("general", "input_format", "lammps");
  if (format != "lammps_metadata_v1" && format != "pilots_frames_v1")
    fail("requires length unit metadata from lammps_metadata_v1 or pilots_frames_v1");
  MeasureCapabilities result;
  result.selection_policy = SelectionPolicy::RequireStatic;
  result.requires_identity_consistent = true;
  result.requires_dfields = {"xu", "yu", "zu"};
  result.group_refs.push_back(cfg.get_string(section, "group"));
  return result;
}

std::unique_ptr<IMeasure> create(const IniConfig& cfg, const std::string& section,
                                 const std::string& instance, const MeasureBuildEnv& env,
                                 const SystemContext&) {
  if (!env.first_frame || !env.selection_provider) fail("missing first frame or selection provider");
  if (env.follow) fail("requires a finite input, follow mode is unsupported");
  const Options opt = read_options(cfg, section);
  const Box& box = env.first_frame->box;
  check_box(box, box);
  const auto group = cfg.get_string(section, "group");
  if (group.empty()) fail("group must name the occluding centers");
  const auto sel = measure_ext::get_static_combined_view(*env.selection_provider, *env.first_frame, group,
      cfg.get_string(section, "topo_group", "all"), cfg.get_string(section, "combine", "A&T"), measure_type);
  if (sel.empty()) fail("empty selection of occluding centers");
  const auto out = measure_ext::resolve_measure_output_path(cfg, section, env, "output", instance + ".dat");
  if (fs::exists(out) && (!fs::is_regular_file(out) || fs::equivalent(out, env.input_path) ||
                          fs::equivalent(out, cfg.file_path())))
    fail("invalid output path: " + out.string());
  return std::make_unique<ProjectedAccessibility>(instance, out, sel, opt, box, env.dry_run);
}

static MeasureRegistrar reg(measure_type, &caps, &create);
} // namespace
} // namespace pilots
