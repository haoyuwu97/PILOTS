#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>

#include <pilots/app/Runner.hpp>
#include <pilots/config/IniConfig.hpp>
#include <pilots/io/TrajectoryReader.hpp>

namespace fs = std::filesystem;

namespace {

// The foreign input consists of one row per frame: timestep and unwrapped x in Å.
// A single tracer/site in a periodic box suffices to check the resulting MSD.
class TracerReader final : public pilots::ITrajectoryReader {
public:
  explicit TracerReader(const std::string& path) : input_(path, std::ios::binary) {
    if (!input_) throw std::runtime_error("cannot open tracer file");
    metadata_.source_length_unit = metadata_.analysis_length_unit = "angstrom";
    metadata_.coordinates = "unwrapped_cartesian";
    metadata_.step_seconds = 0.5;
    metadata_.species.emplace(1, "tracer");
  }

  bool next(pilots::Frame& frame) override {
    std::string line;
    if (!std::getline(input_, line)) {
      if (input_.bad() || !input_.eof()) throw std::runtime_error("tracer read error");
      return false;
    }
    offset_ += line.size() + (input_.eof() ? 0 : 1);
    std::istringstream row(line);
    std::int64_t step;
    double x;
    std::string trailing;
    if (!(row >> step >> x) || row >> trailing || !std::isfinite(x) ||
        (previous_ && step <= *previous_)) {
      throw std::runtime_error("invalid tracer record");
    }
    previous_ = step;
    frame = pilots::Frame{};
    frame.box.xhi = frame.box.yhi = frame.box.zhi = 10.0;
    frame.timestep = step;
    frame.has_type = true;
    frame.resize(1);
    frame.id[0] = 42;
    frame.type[0] = 1;
    frame.species_labels = &metadata_.species;
    frame.xu[0] = x;
    return true;
  }

  std::uint64_t tell_offset() const override { return offset_; }
  const pilots::ReaderMetadata& metadata() const override { return metadata_; }

private:
  std::ifstream input_;
  pilots::ReaderMetadata metadata_;
  std::optional<std::int64_t> previous_;
  std::uint64_t offset_ = 0;
};

struct Workspace {
  explicit Workspace(const fs::path& root) {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    path = root / ("registered-reader-" + std::to_string(stamp));
    if (!fs::create_directory(path)) throw std::runtime_error("temporary directory already exists");
  }
  ~Workspace() {
    std::error_code ec;
    fs::remove_all(path, ec);
  }
  fs::path path;
};

void check_registered_reader(const fs::path& root) {
  Workspace work(root);
  std::ofstream(work.path / "tracer.txt") << "10 7\n12 9\n";
  const fs::path ini = work.path / "tracer.ini";
  std::ofstream(ini) << "[general]\ninput_format = tracer_test\ninput = tracer.txt\n"
                        "output_dir = results\n[groups]\ntracers = species:tracer\n"
                        "[measure.msd]\ntype = msd\ngroup = tracers\ncorrelator = exact\n"
                        "frame_end = 1\nlag_axis = timestep\nremove_drift = false\n"
                        "block_size = 0\noutput = msd.dat\n";
  pilots::ReaderRegistry::instance().add("tracer_test", [](const std::string& path) {
    return std::make_unique<TracerReader>(path);
  });
  const pilots::IniConfig config(ini);
  if (pilots::Runner(config).run() != 0) throw std::runtime_error("registered reader run failed");

  std::ifstream msd(work.path / "results" / "msd.dat");
  std::string line;
  int rows = 0;
  while (std::getline(msd, line)) {
    if (line.empty() || line.front() == '#') continue;
    std::istringstream values(line);
    double step, time, displacement, pairs;
    if (!(values >> step >> time >> displacement >> pairs) ||
        step != 2 || time != 1 || displacement != 4 || pairs != 1) {
      throw std::runtime_error("wrong tracer lag, time, MSD or pair count");
    }
    ++rows;
  }
  if (rows != 1) throw std::runtime_error("expected one tracer MSD result");
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) return 2;
  try {
    check_registered_reader(fs::absolute(argv[1]));
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
