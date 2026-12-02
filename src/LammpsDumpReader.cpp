#include "pilots/io/LammpsDumpReader.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <chrono>
#include <thread>
#include <unordered_set>

#include "pilots/config/IniConfig.hpp"
#include "pilots/core/Timestep.hpp"
#include "pilots/util/Hash.hpp"
#include "pilots/util/Parse.hpp"

namespace pilots {

namespace {

inline std::runtime_error die(const std::string& msg) {
  return std::runtime_error("LammpsDumpReader: " + msg);
}

bool parse_finite_coordinate(std::string_view token, double& value) {
  // std::from_chars omits the optional leading '+' accepted by printf's %g output.
  if (token.starts_with('+')) {
    token.remove_prefix(1);
    if (token.empty() || token.front() == '-') return false;
  }
  const char* end = token.data() + token.size();
  const auto result = std::from_chars(token.data(), end, value);
  return result.ec == std::errc{} && result.ptr == end && std::isfinite(value);
}

struct NeedMoreData {};

ReaderMetadata declared_metadata(const IniConfig& config) {
  const std::string section = "lammps_metadata";
  config.require_unique_keys(section);
  config.require_unique_keys("lammps_species");
  for (const auto& [name, value] : config.section(section)) {
    if (name != "units" && name != "timestep" && name != "model_id" &&
        name != "parent_id" && name != "protocol_id") {
      throw die("unknown [lammps_metadata] key '" + name + "'");
    }
  }
  auto is_token = [](const std::string& value) {
    return !value.empty() && std::all_of(value.begin(), value.end(), [](unsigned char c) {
      return c >= '!' && c <= '~';
    });
  };
  auto identifier = [&](const char* name) {
    auto value = config.get_string(section, name);
    if (!is_token(value)) throw die(std::string(name) + " must be a nonempty printable ASCII token");
    return value;
  };

  ReaderMetadata metadata;
  metadata.metadata_source = "run_config";
  metadata.source_units_style = config.get_string(section, "units");
  if (metadata.source_units_style != "real" && metadata.source_units_style != "metal") {
    throw die("[lammps_metadata] units must be real or metal");
  }
  metadata.source_length_unit = "angstrom";
  metadata.analysis_length_unit = "angstrom";
  metadata.coordinates = "unwrapped_cartesian";
  const bool real_units = metadata.source_units_style == "real";
  metadata.source_time_unit = real_units ? "fs" : "ps";
  const double native_dt = config.get_double(section, "timestep");
  const double seconds = native_dt * (real_units ? 1e-15 : 1e-12);
  if (!std::isfinite(seconds) || !(seconds > 0)) {
    throw die("[lammps_metadata] timestep must convert to finite positive seconds");
  }
  metadata.source_timestep = native_dt;
  metadata.step_seconds = seconds;
  metadata.model_id = identifier("model_id");
  metadata.parent_id = identifier("parent_id");
  metadata.protocol_id = identifier("protocol_id");

  std::unordered_set<std::string> labels;
  for (const auto& [key, label] : config.section("lammps_species")) {
    int type = 0;
    if (!parse_int(key, type) || type <= 0) throw die("invalid [lammps_species] atom type '" + key + "'");
    if (!is_token(label) || label.find_first_of(",;") != std::string::npos) {
      throw die("invalid species label '" + label + "' for type " + key);
    }
    if (!metadata.species.emplace(type, label).second) throw die("duplicate species type " + key);
    if (!labels.insert(label).second) throw die("duplicate species label '" + label + "'");
  }
  if (metadata.species.empty()) throw die("[lammps_species] requires at least one atom type");
  return metadata;
}

} // namespace

LammpsDumpReader::LammpsDumpReader(const std::string& path)
: path_(path), ifs_(path, std::ios::binary) {
  if (!ifs_) {
    throw die("failed to open file: " + path);
  }
  ifs_.exceptions(std::ios::badbit);
}

LammpsDumpReader::LammpsDumpReader(const std::string& path, const IniConfig& config)
    : LammpsDumpReader(path) {
  metadata_ = declared_metadata(config);
}

const ReaderMetadata& LammpsDumpReader::metadata() const {
  return metadata_;
}

std::size_t LammpsDumpReader::count_frames() const {
  std::ifstream input(path_);
  if (!input) throw die("failed to open input for frame count: " + path_);
  input.exceptions(std::ios::badbit);
  std::size_t count = 0;
  std::string line;
  while (std::getline(input, line)) {
    if (line.rfind("ITEM: TIMESTEP", 0) == 0) ++count;
  }
  return count;
}

void LammpsDumpReader::set_follow(bool enable, int poll_ms) {
  follow_ = enable;
  poll_ms_ = (poll_ms > 0) ? poll_ms : 200;
}

void LammpsDumpReader::set_allow_header_change(bool enable) {
  allow_header_change_ = enable;
}

void LammpsDumpReader::set_expected_timestep_stride(std::int64_t stride) {
  if (stride <= 0) throw die("expected_timestep_stride must be a positive integer");
  if (!first_frame_) throw die("set expected_timestep_stride before reading");
  expected_timestep_stride_ = stride;
}

void LammpsDumpReader::set_stop_flag(const volatile std::sig_atomic_t* flag) {
  stop_flag_ = flag;
}

void LammpsDumpReader::enable_prefix_hash() {
  if (last_good_off_ != 0 || ifs_.tellg() != std::streampos(0)) {
    throw die("prefix hashing must be enabled before reading");
  }
  hash_prefix_ = true;
  last_good_hash_ = fnv1a64_bytes(nullptr, 0);
}

std::uint64_t LammpsDumpReader::prefix_hash() const {
  if (!hash_prefix_) throw die("prefix hashing is disabled");
  return last_good_hash_;
}

std::uint64_t LammpsDumpReader::fnv1a64_at_eof(std::uint64_t expected_size) {
  if (!hash_prefix_ || !clean_eof_ || follow_) {
    throw die("full input hashing requires prefix hashing and clean offline EOF");
  }
  const auto state = ifs_.rdstate();
  ifs_.clear();
  const auto off = static_cast<std::streamoff>(ifs_.tellg());
  ifs_.setstate(state);
  if (off < 0 || static_cast<std::uint64_t>(off) != expected_size) {
    throw die("input size disagrees with the byte offset at EOF");
  }
  // The last header scan consumed only empty lines. Keep the checkpoint's
  // offset and digest at the last complete frame even when a trailer exists.
  return attempt_hash_;
}

bool LammpsDumpReader::read_line_(std::string& line) {
  if (!std::getline(ifs_, line)) {
    if (ifs_.bad() || !ifs_.eof()) throw die("error reading input");
    return false;
  }
  if (hash_prefix_) {
    // Binary mode preserves CR. getline consumes LF unless this was the last
    // unterminated line; hash precisely the bytes read from the stream.
    attempt_hash_ = fnv1a64_update(attempt_hash_, line.data(), line.size());
    if (!ifs_.eof()) attempt_hash_ = fnv1a64_update(attempt_hash_, "\n", 1);
  }
  return true;
}

void LammpsDumpReader::seek_verified_prefix(
    std::uint64_t off, std::optional<std::uint64_t> expected_digest) {
  if (!hash_prefix_) throw die("prefix hashing is disabled");
  clean_eof_ = false;
  std::array<char, 65536> buffer;
  auto hash = fnv1a64_bytes(nullptr, 0);
  char last = '\n';
  try {
    ifs_.clear();
    ifs_.seekg(0);
    if (!ifs_) throw die("cannot rewind for checkpoint input verification");
    for (auto left = off; left != 0;) {
      const auto take = std::min<std::uint64_t>(left, buffer.size());
      ifs_.read(buffer.data(), static_cast<std::streamsize>(take));
      if (!ifs_) throw die("checkpoint input is shorter than the saved reader offset");
      hash = fnv1a64_update(hash, buffer.data(), take);
      last = buffer[take - 1];
      left -= take;
    }
    if (expected_digest && hash != *expected_digest) {
      throw die("checkpoint input prefix hash mismatch");
    }
    // A complete final atom row without LF is legal in a static dump. An
    // append must delimit that row rather than silently extend its last token.
    if (last != '\n') {
      auto next = ifs_.peek();
      if (next == '\r') {
        ifs_.get();
        next = ifs_.peek();
        if (next != '\n') throw die("checkpoint input has an incomplete CRLF separator");
        ifs_.seekg(static_cast<std::streamoff>(off));
      }
      if (next != std::char_traits<char>::eof() && next != '\n') {
        throw die("checkpoint input extends an unterminated atom row");
      }
      ifs_.clear();
    }
  } catch (...) {
    ifs_.clear();
    ifs_.seekg(static_cast<std::streamoff>(last_good_off_));
    throw;
  }
  if (off != last_good_off_) timestep_range_.reset();
  last_good_off_ = off;
  last_good_hash_ = hash;
}

void LammpsDumpReader::seek_verified_prefix(
    std::uint64_t off, std::optional<std::uint64_t> expected_digest,
    std::int64_t first_timestep, std::int64_t last_timestep) {
  if (first_timestep != last_timestep) checked_timestep_delta(last_timestep, first_timestep);
  seek_verified_prefix(off, expected_digest);
  timestep_range_.emplace(first_timestep, last_timestep);
}

void LammpsDumpReader::seek_offset(std::uint64_t off) {
  if (hash_prefix_) {
    seek_verified_prefix(off, std::nullopt);
    return;
  }
  clean_eof_ = false;
  ifs_.clear();
  ifs_.seekg(static_cast<std::streamoff>(off), std::ios::beg);
  if (!ifs_) {
    throw die("seek_offset failed (offset out of range?)");
  }
  if (off != last_good_off_) timestep_range_.reset();
  last_good_off_ = off;
}

bool LammpsDumpReader::next(Frame& frame) {
  if (clean_eof_) {
    if (!follow_) return false;
    // Follow from the committed frame boundary, including any separators.
    clean_eof_ = false;
    ifs_.clear();
    ifs_.seekg(static_cast<std::streamoff>(last_good_off_));
  }
  while (true) {
    const std::streampos pos = ifs_.tellg();
    attempt_hash_ = last_good_hash_;
    try {

        if (!read_header_(frame)) {
          if (follow_) throw NeedMoreData{};
          clean_eof_ = true;
          return false;
        }

        // ATOMS header
        std::string line;
        if (!read_line_(line)) {
          if (follow_ && ifs_.eof()) throw NeedMoreData{};
          throw die("unexpected EOF while reading ITEM: ATOMS header");
        }
        // An unterminated header may still acquire columns. Cache only a
        // complete line so the retry does not see an artificial schema change.
        if (follow_ && ifs_.eof()) throw NeedMoreData{};
        if (line.rfind("ITEM: ATOMS", 0) != 0) {
          throw die("expected 'ITEM: ATOMS ...' but got: " + line);
        }
        parse_atoms_header_(line);

        // Update per-frame presence flags (based on the validated header schema).
        frame.has_type = (col_.type >= 0);
        frame.has_mol  = (col_.mol >= 0);
        frame.species_labels = metadata_.species.empty() ? nullptr : &metadata_.species;
        if (frame.species_labels && !frame.has_type) {
          throw die("lammps_metadata_v1 requires an ATOMS type column");
        }

        // Callers may pass a fresh Frame on any step. Reuse existing storage
        // and restore canonical first-frame metadata when switching buffers.
        const bool needs_identity = frame.extra_schema != &extra_schema_ || frame.id.size() != natoms_ ||
            (frame.has_type && frame.type.size() != natoms_) || (frame.has_mol && frame.mol.size() != natoms_);
        frame.resize(natoms_);
        if (!first_frame_ && needs_identity) {
          frame.id = ids_first_;
          frame.type = types_first_;
          frame.mol = molecules_first_;
        }

        // Bind the reader-owned extra schema to the frame and mark present fields for this frame.
        frame.bind_extra_schema(&extra_schema_);
        frame.clear_extra_presence();
        std::vector<double*> extra_ptrs;
        extra_ptrs.resize(extra_specs_.size(), nullptr);
        for (std::size_t e = 0; e < extra_specs_.size(); ++e) {
          const auto fid = extra_specs_[e].fid;
          frame.mark_extra_present(fid);
          extra_ptrs[e] = frame.ensure_extra_storage(fid).data();
        }

        if (frame.natoms != natoms_) {
          throw die("natoms mismatch between frames");
        }

        // Read atoms (N lines)
        std::string atom_line;
        std::vector<std::int64_t> ids_tmp;
        if (first_frame_) {
          ids_tmp.resize(natoms_);
        } else {
          // Reset on every attempt, including a retry after a partial frame.
          seen_in_frame_.assign(natoms_, 0);
        }

        // Local storage for extra field values for one atom line.
        // Each extra field corresponds to a concrete column present in the ATOMS header.
        std::vector<double> extra_values(extra_specs_.size(), 0.0);

        const int expected_cols = static_cast<int>(extra_slot_by_col_.size());
        for (std::size_t row = 0; row < natoms_; ++row) {
          if (!read_line_(atom_line)) {
            if (follow_ && ifs_.eof()) throw NeedMoreData{};
            throw die("unexpected EOF while reading atom lines");
          }
          // An unterminated row in a growing dump can still change, even if its
          // current last token already parses as an integer (e.g. 1 becoming 12).
          if (follow_ && ifs_.eof()) throw NeedMoreData{};

          const char* p = atom_line.data();
          const char* end = p + atom_line.size();

          std::string_view tok;
          int col_idx = 0;

          std::int64_t id = -1;
          int type = 0;
          std::int64_t mol = 0;

          std::array<double,3> position{};
          std::array<std::int64_t,3> images{};

          while (next_token(p, end, tok)) {
            if (col_idx == col_.id) {
              if (!parse_int(tok, id)) {
                if (follow_ && ifs_.eof()) throw NeedMoreData{};
                throw die("failed to parse id");
              }
            } else if (col_idx == col_.type) {
              if (!parse_int(tok, type)) {
                throw die("failed to parse type at timestep " + std::to_string(frame.timestep));
              }
              // Later frames already verify each type against its original atom ID.
              if (first_frame_ && frame.species_labels && !metadata_.species.contains(type)) {
                throw die("undeclared species type " + std::to_string(type) + " at timestep " +
                          std::to_string(frame.timestep));
              }
            } else if (col_idx == col_.mol) {
              if (!parse_int(tok, mol)) {
                throw die("failed to parse mol at timestep " + std::to_string(frame.timestep));
              }
            }
            const auto coord = std::find(col_.position_columns.begin(), col_.position_columns.end(), col_idx);
            const bool is_position = coord != col_.position_columns.end();
            double scalar = 0.0;
            if (is_position) {
              if (!parse_finite_coordinate(tok, scalar)) {
                if (follow_ && ifs_.eof()) throw NeedMoreData{};
                throw die("failed to parse finite coordinate '" + atoms_fields_first_[col_idx] + "'");
              }
              position[coord - col_.position_columns.begin()] = scalar;
            } else if (col_.wrapped) {
              const auto image = std::find(col_.image_columns.begin(), col_.image_columns.end(), col_idx);
              if (image != col_.image_columns.end() && !parse_int(tok, images[image - col_.image_columns.begin()])) {
                if (follow_ && ifs_.eof()) throw NeedMoreData{};
                throw die("failed to parse image flag '" + atoms_fields_first_[col_idx] + "'");
              }
            }

            // Scaled coordinates have always been accessible as raw extra
            // fields. Share the parsed value when this is also the active form.
            if (col_idx < expected_cols) {
              const int slot = extra_slot_by_col_[col_idx];
              if (slot >= 0) {
                if (!is_position && !parse_double(tok, scalar)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse extra field '" + extra_specs_[slot].name + "'");
                }
                extra_values[slot] = scalar;
              }
            }

            ++col_idx;
          }

          if (expected_cols > 0 && col_idx != expected_cols) {
            // If the line has too few/many columns compared to the ATOMS header, treat as incomplete in follow mode at EOF.
            if (follow_ && ifs_.eof()) throw NeedMoreData{};
            throw die("atom line column count mismatch vs ATOMS header");
          }

          if (col_.scaled) {
            if (col_.wrapped) {
              for (std::size_t axis = 0; axis < 3; ++axis) {
                position[axis] += static_cast<double>(images[axis]);
              }
            }
            position = frame.box.from_lambda(position[0], position[1], position[2]);
          } else if (col_.wrapped) {
            position = frame.box.unwrap(position[0], position[1], position[2], images[0], images[1], images[2]);
          }
          const auto& [ux, uy, uz] = position;
          if (!std::isfinite(ux) || !std::isfinite(uy) || !std::isfinite(uz)) {
            throw die("non-finite Cartesian position after coordinate conversion");
          }

          if (first_frame_) {
            // Canonical order = row order in the first frame
            ids_tmp[row] = id;
            frame.id[row] = id;
            if (frame.has_type) frame.type[row] = type;
            if (frame.has_mol)  frame.mol[row] = mol;
            frame.xu[row] = ux;
            frame.yu[row] = uy;
            frame.zu[row] = uz;

            // Store extras (canonical row order on first frame)
            for (std::size_t e = 0; e < extra_specs_.size(); ++e) {
              extra_ptrs[e][row] = extra_values[e];
              extra_values[e] = 0.0;
            }
          } else {
            const std::size_t idx = lookup_idx_(id);
            if (seen_in_frame_[idx]) {
              throw die("duplicate atom id " + std::to_string(id) +
                        " at timestep " + std::to_string(frame.timestep));
            }
            if (frame.has_type && type != types_first_[idx]) {
              throw die("atom type changed for atom ID " + std::to_string(id) +
                        " at timestep " + std::to_string(frame.timestep) + ": first " +
                        std::to_string(types_first_[idx]) + ", observed " + std::to_string(type));
            }
            if (frame.has_mol && mol != molecules_first_[idx]) {
              throw die("molecule ID changed for atom ID " + std::to_string(id) +
                        " at timestep " + std::to_string(frame.timestep) + ": first " +
                        std::to_string(molecules_first_[idx]) + ", observed " + std::to_string(mol));
            }
            seen_in_frame_[idx] = 1;
            frame.xu[idx] = ux;
            frame.yu[idx] = uy;
            frame.zu[idx] = uz;

            for (std::size_t e = 0; e < extra_specs_.size(); ++e) {
              extra_ptrs[e][idx] = extra_values[e];
              extra_values[e] = 0.0;
            }
          }
        }

        if (first_frame_) {
          ids_first_ = std::move(ids_tmp);
          types_first_ = frame.type;
          molecules_first_ = frame.mol;
          build_id_map_();
          first_frame_ = false;
        }

        // Record checkpoint offset after a fully-read frame.
        // Note: tellg() may return -1 if eofbit is set; clear/restore to obtain a stable offset.
        std::streamoff off = static_cast<std::streamoff>(ifs_.tellg());
        if (off < 0) {
          const auto st = ifs_.rdstate();
          ifs_.clear();
          off = static_cast<std::streamoff>(ifs_.tellg());
          ifs_.setstate(st);
        }
        if (off < 0) throw die("cannot determine the boundary of the completed frame");
        if (timestep_range_) {
          auto& [first, previous] = *timestep_range_;
          const auto delta = checked_timestep_delta(frame.timestep, previous);
          // Nonadjacent lag calculations also use signed integration-step differences.
          checked_timestep_delta(frame.timestep, first);
          if (expected_timestep_stride_ && delta != *expected_timestep_stride_) {
            throw die("expected_timestep_stride " + std::to_string(*expected_timestep_stride_) +
                      ", observed " + std::to_string(delta) + " between timesteps " +
                      std::to_string(previous) + " and " + std::to_string(frame.timestep));
          }
          previous = frame.timestep;
        } else {
          timestep_range_.emplace(frame.timestep, frame.timestep);
        }
        last_good_off_ = static_cast<std::uint64_t>(off);
        last_good_hash_ = attempt_hash_;

        return true;
    } catch (const NeedMoreData&) {
      if (!follow_) return false;
      if (stop_flag_ && *stop_flag_) return false;
      ifs_.clear();
      if (pos != std::streampos(-1)) {
        ifs_.seekg(pos);
      }
      std::this_thread::sleep_for(std::chrono::milliseconds(poll_ms_));
      continue;
    }
  }
}


bool LammpsDumpReader::read_header_(Frame& frame) {
  std::string line;

  // Strict ITEM sequence: the next non-empty line must be ITEM: TIMESTEP.
  while (read_line_(line)) {
    if (line.empty() || line == "\r") continue;
    // A partial header in follow mode may still grow.
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    constexpr std::string_view time_header = "ITEM: TIMESTEP";
    if (line.starts_with(time_header) &&
        line.find_first_not_of(" \t\r", time_header.size()) == std::string::npos) break;
    throw die("expected 'ITEM: TIMESTEP' but got: " + line);
  }

  if (!ifs_) {
    return false; // EOF
  }

  // timestep value
  if (!read_line_(line)) {
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    throw die("unexpected EOF while reading timestep");
  }
  {
    std::vector<std::string_view> toks;
    split_ws(line, toks);
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    if (toks.size() != 1) throw die("expected one integer timestep");
    auto token = toks.front();
    if (token.starts_with('+')) {
      token.remove_prefix(1);
      if (token.empty() || token.front() == '-') throw die("failed to parse timestep");
    }
    std::int64_t ts = 0;
    if (!parse_int(token, ts)) {
      throw die("failed to parse timestep");
    }
    frame.timestep = ts;
  }

  // ITEM: NUMBER OF ATOMS
  if (!read_line_(line)) {
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    throw die("unexpected EOF while reading NUMBER OF ATOMS header");
  }
  if (line.rfind("ITEM: NUMBER OF ATOMS", 0) != 0) {
    throw die("expected 'ITEM: NUMBER OF ATOMS' but got: " + line);
  }
  if (!read_line_(line)) {
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    throw die("unexpected EOF while reading natoms");
  }
  {
    std::vector<std::string_view> toks;
    split_ws(line, toks);
    if (toks.empty()) throw die("empty natoms line");
    std::int64_t n = 0;
    if (!parse_int(toks[0], n) || n <= 0) {
      if (follow_ && ifs_.eof()) throw NeedMoreData{};
      throw die("failed to parse natoms");
    }
    if (first_frame_) {
      natoms_ = static_cast<std::size_t>(n);
      frame.resize(natoms_);
    } else {
      if (static_cast<std::size_t>(n) != natoms_) {
        throw die("natoms changed between frames; unsupported");
      }
      frame.natoms = natoms_;
    }
  }

  // ITEM: BOX BOUNDS ...
  if (!read_line_(line)) {
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    throw die("unexpected EOF while reading BOX BOUNDS header");
  }
  if (follow_ && ifs_.eof()) throw NeedMoreData{};
  if (line.rfind("ITEM: BOX BOUNDS", 0) != 0) {
    throw die("expected 'ITEM: BOX BOUNDS' but got: " + line);
  }

  if (!read_box_(frame, line)) {
    throw die("failed to parse BOX BOUNDS");
  }

  return true;
}

bool LammpsDumpReader::read_box_(Frame& frame, const std::string& header_line) {
  std::vector<std::string_view> toks;
  split_ws(header_line, toks);

  if (toks.size() >= 4 && toks[3] == "abc") {
    throw die("general triclinic BOX BOUNDS (abc origin) are unsupported");
  }
  const bool triclinic = toks.size() == 9 && toks[3] == "xy" &&
                         toks[4] == "xz" && toks[5] == "yz";
  if ((toks.size() != 6 && !triclinic) || toks[2] != "BOUNDS") {
    throw die("expected BOX BOUNDS [xy xz yz] followed by three boundary flags");
  }
  // Downstream observables assume periodicity along all three cell vectors.
  const std::size_t first_flag = triclinic ? 6 : 3;
  for (std::size_t axis = 0; axis < 3; ++axis) {
    if (toks[first_flag + axis] != "pp") {
      throw die("only fully periodic BOX BOUNDS (pp pp pp) are supported");
    }
  }

  std::array<std::array<double, 3>, 3> bounds{};
  const std::size_t fields = triclinic ? 3 : 2;
  std::string line;
  for (auto& row : bounds) {
    if (!read_line_(line)) {
      if (follow_ && ifs_.eof()) throw NeedMoreData{};
      return false;
    }
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    split_ws(line, toks);
    if (toks.size() != fields) throw die("wrong field count in BOX BOUNDS row");
    for (std::size_t col = 0; col < fields; ++col) {
      if (!parse_finite_coordinate(toks[col], row[col])) {
        throw die("expected a finite number in BOX BOUNDS row");
      }
    }
  }

  Box box;
  box.triclinic = triclinic;
  box.xlo = bounds[0][0];  box.xhi = bounds[0][1];
  box.ylo = bounds[1][0];  box.yhi = bounds[1][1];
  box.zlo = bounds[2][0];  box.zhi = bounds[2][1];
  if (triclinic) {
    // LAMMPS writes the enclosing axis-aligned bounds of a tilted cell.
    box.xy = bounds[0][2];
    box.xz = bounds[1][2];
    box.yz = bounds[2][2];
    box.xlo -= std::min({0.0, box.xy, box.xz, box.xy + box.xz});
    box.xhi -= std::max({0.0, box.xy, box.xz, box.xy + box.xz});
    box.ylo -= std::min(0.0, box.yz);
    box.yhi -= std::max(0.0, box.yz);
  }
  box.validate();
  frame.box = box;
  return true;
}

void LammpsDumpReader::parse_atoms_header_(const std::string& atoms_header_line) {
  std::vector<std::string_view> toks;
  split_ws(atoms_header_line, toks);
  if (toks.size() < 3) {
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    throw die("ATOMS header too short");
  }

  // Schema validation: enforce stable header across frames.
  // We compare the full field list (in order) excluding the leading "ITEM: ATOMS" tokens.
  {
    std::vector<std::string> fields;
    fields.reserve(toks.size() - 2);
    for (std::size_t i = 2; i < toks.size(); ++i) fields.emplace_back(std::string(toks[i]));
    if (!atoms_fields_set_) {
      atoms_fields_first_ = fields;
      atoms_fields_set_ = true;
    } else {
      bool same = (fields.size() == atoms_fields_first_.size());
      if (same) {
        for (std::size_t i = 0; i < fields.size(); ++i) {
          if (fields[i] != atoms_fields_first_[i]) { same = false; break; }
        }
      }
      if (!same) {
        if (!allow_header_change_) {
          if (follow_ && ifs_.eof()) throw NeedMoreData{};
          throw die("ATOMS header changed between frames (field name/order mismatch)");
        }
        // Accept header changes: rebuild column mapping for this frame.
        // Newly seen columns will extend the reader-owned FieldSchema.
        atoms_fields_first_ = fields;
      }
    }
  }

  col_ = ColSpec{};

  auto column = [&](std::string_view name) -> int {
    const auto first = toks.begin() + 2;
    const auto it = std::find(first, toks.end(), name);
    if (it == toks.end()) return -1;
    if (std::find(it + 1, toks.end(), name) != toks.end()) {
      throw die("duplicate ATOMS column '" + std::string(name) + "'");
    }
    return static_cast<int>(it - first);
  };
  col_.id = column("id");
  col_.type = column("type");
  col_.mol = std::max(column("mol"), column("molecule"));
  col_.image_columns = {column("ix"), column("iy"), column("iz")};

  auto complete = [](const std::array<int,3>& columns) {
    return std::all_of(columns.begin(), columns.end(), [](int index) { return index >= 0; });
  };
  const bool have_images = complete(col_.image_columns);
  const std::array<int,3> xu{column("xu"), column("yu"), column("zu")};
  const std::array<int,3> x{column("x"), column("y"), column("z")};
  const std::array<int,3> xsu{column("xsu"), column("ysu"), column("zsu")};
  const std::array<int,3> xs{column("xs"), column("ys"), column("zs")};
  // Preserve Cartesian precedence for dumps carrying several representations.
  if (complete(xu)) {
    col_.position_columns = xu;
  } else if (complete(x) && have_images) {
    col_.position_columns = x;
    col_.wrapped = true;
  } else if (complete(xsu)) {
    col_.position_columns = xsu;
    col_.scaled = true;
  } else if (complete(xs) && have_images) {
    col_.position_columns = xs;
    col_.scaled = true;
    col_.wrapped = true;
  } else {
    if (follow_ && ifs_.eof()) throw NeedMoreData{};
    throw die("required complete coordinates: (xu,yu,zu) or (xsu,ysu,zsu), "
              "or (x,y,z) or (xs,ys,zs) with all image flags (ix,iy,iz)");
  }

  if (col_.id < 0) {
    throw die("ATOMS header missing required field 'id'");
  }

  // Core field presence must remain consistent with the first frame.
  // This is enforced even when allow_header_change is enabled, because optional
  // core arrays (type/mol) are only stored in the canonical (first-frame) order.
  // Allowing them to appear/disappear mid-run would introduce ambiguous semantics
  // and can lead to crashes when measures expect stable availability.
  const bool cur_has_type = (col_.type >= 0);
  const bool cur_has_mol  = (col_.mol  >= 0);
  if (first_frame_) {
    first_has_type_ = cur_has_type;
    first_has_mol_  = cur_has_mol;
  } else {
    if (cur_has_type != first_has_type_) {
      throw die(std::string("ATOMS header core field presence changed: 'type' is ") +
                (cur_has_type ? "present" : "absent") +
                " but in the first frame it was " + (first_has_type_ ? "present" : "absent") +
                ". This is not allowed; keep core fields stable across frames.");
    }
    if (cur_has_mol != first_has_mol_) {
      throw die(std::string("ATOMS header core field presence changed: 'mol'/'molecule' is ") +
                (cur_has_mol ? "present" : "absent") +
                " but in the first frame it was " + (first_has_mol_ ? "present" : "absent") +
                ". This is not allowed; keep core fields stable across frames.");
    }
  }

  // Build extra field column mapping.
  // We automatically capture ALL non-core numeric columns present in the ATOMS header.
  // Only columns explicitly present in the dump header will be available via Frame.extra.
  extra_specs_.clear();
  extra_slot_by_col_.clear();

  const int ncols = static_cast<int>(toks.size() - 2);
  extra_slot_by_col_.assign(static_cast<std::size_t>(ncols), -1);

  auto is_core = [&](std::string_view name) {
    return (name == "id" || name == "type" || name == "mol" || name == "molecule" ||
            name == "x"  || name == "y"  || name == "z" ||
            name == "xu" || name == "yu" || name == "zu" ||
            name == "ix" || name == "iy" || name == "iz");
  };

  extra_specs_.reserve(toks.size() > 2 ? (toks.size() - 2) : 0);

  // Insert all non-core columns as extra scalar fields in the reader-owned schema.
  for (std::size_t i = 2; i < toks.size(); ++i) {
    const std::string_view name = toks[i];
    if (is_core(name)) continue;
    const int c = static_cast<int>(i - 2);
    const std::string sname(name);
    const std::size_t fid = extra_schema_.ensure(sname, FieldSchema::DType::F64, 1);
    extra_specs_.push_back(ExtraSpec{sname, fid, c});
  }

  // Build quick lookup from column index -> extra slot index.
  for (std::size_t slot = 0; slot < extra_specs_.size(); ++slot) {
    const int c = extra_specs_[slot].col;
    if (c < 0) {
      throw die("internal error: negative extra field column for '" + extra_specs_[slot].name + "'");
    }
    if (c >= ncols) {
      throw die("internal error: extra field column index out of range for '" + extra_specs_[slot].name + "'");
    }
    if (extra_slot_by_col_[static_cast<std::size_t>(c)] != -1) {
      throw die("duplicate column mapping for extra field at column " + std::to_string(c));
    }
    extra_slot_by_col_[static_cast<std::size_t>(c)] = static_cast<int>(slot);
  }
}

void LammpsDumpReader::build_id_map_() {
  if (ids_first_.empty()) {
    throw die("internal error: cannot build id map from empty first frame");
  }

  std::int64_t max_id = 0;
  for (auto id : ids_first_) {
    if (id < 0) throw die("negative atom id in first frame");
    if (id > max_id) max_id = id;
  }

  const double sparsity = (static_cast<double>(max_id) + 1.0) / static_cast<double>(natoms_);
  use_dense_map_ = (sparsity <= 10.0) && (max_id <= static_cast<std::int64_t>(std::numeric_limits<int>::max() - 1));

  if (use_dense_map_) {
    id2idx_.assign(static_cast<std::size_t>(max_id) + 1, -1);
    for (std::size_t i = 0; i < ids_first_.size(); ++i) {
      const std::int64_t id = ids_first_[i];
      if (id2idx_[static_cast<std::size_t>(id)] != -1) {
        throw die("duplicate atom id in first frame: " + std::to_string(id));
      }
      id2idx_[static_cast<std::size_t>(id)] = static_cast<int>(i);
    }
  } else {
    id2idx_hash_.reserve(ids_first_.size() * 2);
    for (std::size_t i = 0; i < ids_first_.size(); ++i) {
      const std::int64_t id = ids_first_[i];
      auto [it, ok] = id2idx_hash_.emplace(id, i);
      if (!ok) {
        throw die("duplicate atom id in first frame (hash): " + std::to_string(id));
      }
    }
  }
}

std::size_t LammpsDumpReader::lookup_idx_(std::int64_t id) const {
  if (use_dense_map_) {
    if (id < 0 || static_cast<std::size_t>(id) >= id2idx_.size()) {
      throw die("atom id out of dense map range: " + std::to_string(id));
    }
    const int idx = id2idx_[static_cast<std::size_t>(id)];
    if (idx < 0) {
      throw die("atom id not found in first frame: " + std::to_string(id));
    }
    return static_cast<std::size_t>(idx);
  }

  auto it = id2idx_hash_.find(id);
  if (it == id2idx_hash_.end()) {
    throw die("atom id not found in first frame (hash): " + std::to_string(id));
  }
  return it->second;
}

} // namespace pilots
