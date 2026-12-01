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

} // namespace

LammpsDumpReader::LammpsDumpReader(const std::string& path)
: path_(path), ifs_(path, std::ios::binary) {
  if (!ifs_) {
    throw die("failed to open file: " + path);
  }
  ifs_.exceptions(std::ios::badbit);
}

const ReaderMetadata& LammpsDumpReader::metadata() const {
  // A LAMMPS dump header has no physical unit or parent/model declaration.
  static const ReaderMetadata metadata;
  return metadata;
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

bool LammpsDumpReader::read_line_(std::string& line) {
  if (!std::getline(ifs_, line)) return false;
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
  ifs_.clear();
  ifs_.seekg(static_cast<std::streamoff>(off), std::ios::beg);
  if (!ifs_) {
    throw die("seek_offset failed (offset out of range?)");
  }
  if (off != last_good_off_) timestep_range_.reset();
  last_good_off_ = off;
}

bool LammpsDumpReader::next(Frame& frame) {
  while (true) {
    const std::streampos pos = ifs_.tellg();
    attempt_hash_ = last_good_hash_;
    try {

        if (!read_header_(frame)) {
          if (follow_) throw NeedMoreData{};
          return false;
        }

        // ATOMS header
        std::string line;
        if (!read_line_(line)) {
          if (follow_ && ifs_.eof()) throw NeedMoreData{};
          throw die("unexpected EOF while reading ITEM: ATOMS header");
        }
        if (line.rfind("ITEM: ATOMS", 0) != 0) {
          // In follow mode, a partially-written header line at EOF should be treated as incomplete data.
          if (follow_ && ifs_.eof()) throw NeedMoreData{};
          throw die("expected 'ITEM: ATOMS ...' but got: " + line);
        }
        parse_atoms_header_(line);

        // Update per-frame presence flags (based on the validated header schema).
        frame.has_type = (col_.type >= 0);
        frame.has_mol  = (col_.mol >= 0);
        frame.species_labels = nullptr;  // Native dumps carry numeric atom types.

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

        if (!col_.have_unwrapped() && !col_.have_wrapped_with_images()) {
          throw die("dump must contain either (xu,yu,zu) or (x,y,z) with (ix,iy,iz)");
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

          double xu = 0.0, yu = 0.0, zu = 0.0;
          double x = 0.0, y = 0.0, z = 0.0;
          std::int64_t ix = 0, iy = 0, iz = 0;

          bool have_id = false;
          bool have_type = col_.type < 0;
          bool have_mol  = col_.mol < 0;
          bool have_xu = !col_.have_unwrapped();
          bool have_yu = !col_.have_unwrapped();
          bool have_zu = !col_.have_unwrapped();
          bool have_x  = col_.have_unwrapped();
          bool have_y  = col_.have_unwrapped();
          bool have_z  = col_.have_unwrapped();
          bool have_ix = col_.have_unwrapped();
          bool have_iy = col_.have_unwrapped();
          bool have_iz = col_.have_unwrapped();

          while (next_token(p, end, tok)) {
            if (col_idx == col_.id) {
              if (!parse_int(tok, id)) {
                if (follow_ && ifs_.eof()) throw NeedMoreData{};
                throw die("failed to parse id");
              }
              have_id = true;
            } else if (col_idx == col_.type) {
              if (!parse_int(tok, type)) {
                throw die("failed to parse type at timestep " + std::to_string(frame.timestep));
              }
              have_type = true;
            } else if (col_idx == col_.mol) {
              if (!parse_int(tok, mol)) {
                throw die("failed to parse mol at timestep " + std::to_string(frame.timestep));
              }
              have_mol = true;
            }
            // Extra scalar fields (auto-captured from header)
            if (!extra_specs_.empty() && col_idx >= 0 && col_idx < static_cast<int>(extra_slot_by_col_.size())) {
              const int slot = extra_slot_by_col_[col_idx];
              if (slot >= 0) {
                double v = 0.0;
                if (!parse_double(tok, v)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse extra field '" + extra_specs_[static_cast<std::size_t>(slot)].name + "'");
                }
                extra_values[static_cast<std::size_t>(slot)] = v;
              }
            }
            if (col_.have_unwrapped()) {
              if (col_idx == col_.xu) {
                if (!parse_finite_coordinate(tok, xu)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse xu");
                }
                have_xu = true;
              } else if (col_idx == col_.yu) {
                if (!parse_finite_coordinate(tok, yu)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse yu");
                }
                have_yu = true;
              } else if (col_idx == col_.zu) {
                if (!parse_finite_coordinate(tok, zu)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse zu");
                }
                have_zu = true;
              }
            } else {
              if (col_idx == col_.x) {
                if (!parse_finite_coordinate(tok, x)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse x");
                }
                have_x = true;
              } else if (col_idx == col_.y) {
                if (!parse_finite_coordinate(tok, y)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse y");
                }
                have_y = true;
              } else if (col_idx == col_.z) {
                if (!parse_finite_coordinate(tok, z)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse z");
                }
                have_z = true;
              } else if (col_idx == col_.ix) {
                if (!parse_int(tok, ix)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse ix");
                }
                have_ix = true;
              } else if (col_idx == col_.iy) {
                if (!parse_int(tok, iy)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse iy");
                }
                have_iy = true;
              } else if (col_idx == col_.iz) {
                if (!parse_int(tok, iz)) {
                  if (follow_ && ifs_.eof()) throw NeedMoreData{};
                  throw die("failed to parse iz");
                }
                have_iz = true;
              }
            }

            ++col_idx;
          }

          if (!have_id || !have_type || !have_mol || !have_xu || !have_yu || !have_zu || !have_x || !have_y || !have_z || !have_ix || !have_iy || !have_iz) {
            if (follow_ && ifs_.eof()) throw NeedMoreData{};
            throw die("atom line missing required fields (incomplete line)");
          }

          if (expected_cols > 0 && col_idx != expected_cols) {
            // If the line has too few/many columns compared to the ATOMS header, treat as incomplete in follow mode at EOF.
            if (follow_ && ifs_.eof()) throw NeedMoreData{};
            throw die("atom line column count mismatch vs ATOMS header");
          }

          double ux, uy, uz;
          if (col_.have_unwrapped()) {
            ux = xu; uy = yu; uz = zu;
          } else {
            auto u = frame.box.unwrap(x, y, z, ix, iy, iz);
            ux = u[0]; uy = u[1]; uz = u[2];
            if (!std::isfinite(ux) || !std::isfinite(uy) || !std::isfinite(uz)) {
              throw die("non-finite Cartesian position after applying image flags");
            }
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

  // Fields start at toks[2]
  for (std::size_t i = 2; i < toks.size(); ++i) {
    const std::string_view name = toks[i];
    const int idx = static_cast<int>(i - 2);

    if (name == "id") col_.id = idx;
    else if (name == "type") col_.type = idx;
    else if (name == "mol" || name == "molecule") col_.mol = idx;
    else if (name == "xu") col_.xu = idx;
    else if (name == "yu") col_.yu = idx;
    else if (name == "zu") col_.zu = idx;
    else if (name == "x") col_.x = idx;
    else if (name == "y") col_.y = idx;
    else if (name == "z") col_.z = idx;
    else if (name == "ix") col_.ix = idx;
    else if (name == "iy") col_.iy = idx;
    else if (name == "iz") col_.iz = idx;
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
