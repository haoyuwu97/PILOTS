#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <csignal>
#include <fstream>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "pilots/io/TrajectoryReader.hpp"

namespace pilots {

class LammpsDumpReader : public ITrajectoryReader {
public:
  // Reader automatically captures ALL per-atom columns present in the dump "ITEM: ATOMS" header.
  // - Core fields (id/type/mol and coordinates) are stored in dedicated Frame arrays.
  // - Any additional numeric scalar columns are stored as Frame extra fields using a reader-owned
  //   FieldSchema (name -> field_id), and written into Frame::extra_values[field_id] (SoA).
  // NOTE: Only columns explicitly present in the dump header are available.
  // Measures must explicitly require the fields they need; missing fields should trigger an error.
  explicit LammpsDumpReader(const std::string& path);
  // Apply a versioned, explicitly supplied native LAMMPS metadata declaration.
  LammpsDumpReader(const std::string& path, const IniConfig& config);

  // Follow mode: if enabled, next(frame) will block and wait for additional data when reaching EOF.
  // Useful for reading a dump file while LAMMPS is still writing it.
  void set_follow(bool enable, int poll_ms = 200) override;

  // By default, PILOTS requires a stable "ITEM: ATOMS" header across frames.
  // If allow_header_change is enabled, the reader will accept header changes by
  // rebuilding the per-frame column mapping (and expanding the internal FieldSchema
  // for new columns). Missing fields required by measures will still fail-fast.
  // NOTE: even with allow_header_change enabled, the presence of core identity
  // fields (type/mol) must remain consistent with the first frame. This avoids
  // ambiguous semantics and prevents crashes when optional core arrays would
  // otherwise appear/disappear mid-run.
  void set_allow_header_change(bool enable) override;

  // Optional cadence in integration steps per saved frame. Set before reading.
  // Without it, irregular but strictly increasing steps are accepted.
  void set_expected_timestep_stride(std::int64_t stride) override;

  // Optional: stop flag for follow mode. If provided and becomes non-zero, next() will return false.
  void set_stop_flag(const volatile std::sig_atomic_t* flag) override;

  // Read next frame into `frame`. On the first frame, also populates:
  // frame.id, frame.type, frame.mol (canonical ordering = first frame file order)
  // Each later frame must contain the same IDs exactly once, in any row order.
  // Declared type and molecule assignments are checked by ID on every frame.
  // Inspect frame data only after next() returns true. An invalid frame throws
  // without advancing tell_offset(). Returns false on EOF or a follow-mode stop.
  bool next(Frame& frame) override;

  const ReaderMetadata& metadata() const override;
  std::size_t count_frames() const override;
  bool supports_checkpoint() const override { return true; }

  std::size_t natoms() const { return natoms_; }

  // P0: checkpoint/resume support.
  // Returns the byte offset (from file begin) immediately after the last successfully read full frame.
  std::uint64_t tell_offset() const override { return last_good_off_; }

  // Optional raw-byte integrity check for append-only inputs. Enable before the first read.
  // The digest covers the bytes up to tell_offset(), even after a partial-frame retry.
  void enable_prefix_hash() override;
  std::uint64_t prefix_hash() const override;
  // After clean offline EOF, include any trailing empty lines in the digest.
  // Requires prefix hashing and a cursor matching the original file size.
  std::uint64_t fnv1a64_at_eof(std::uint64_t expected_size);
  // Replay the prefix once in bounded memory. A missing digest is for migration
  // from old checkpoints whose original input bytes cannot be verified.
  void seek_verified_prefix(std::uint64_t off, std::optional<std::uint64_t> expected_digest);

  // Resume with a previously verified timeline from the consumed prefix.
  void seek_verified_prefix(std::uint64_t off, std::optional<std::uint64_t> expected_digest,
                            std::int64_t first_timestep, std::int64_t last_timestep) override;

  // Seek to a previously stored offset (from tell_offset). This should land on a frame boundary.
  // A seek to a different offset without a timeline starts a new sequence of step checks.
  void seek_offset(std::uint64_t off);

private:
  ReaderMetadata metadata_;

  struct ColSpec {
    int id = -1;
    int type = -1;
    int mol = -1;

    // Select one complete representation per frame. Wrapped positions require
    // image flags, even on the first frame of a trajectory.
    std::array<int,3> position_columns{-1, -1, -1};
    std::array<int,3> image_columns{-1, -1, -1};
    bool scaled = false;
    bool wrapped = false;
  };

  std::string path_;
  std::ifstream ifs_;
  bool follow_ = false;
  int poll_ms_ = 200;
  const volatile std::sig_atomic_t* stop_flag_ = nullptr;
  bool allow_header_change_ = false;
  bool first_frame_ = true;
  std::size_t natoms_ = 0;

  // Byte offset after the last successfully read full frame.
  std::uint64_t last_good_off_ = 0;
  // First and latest completed step in the current contiguous read.
  std::optional<std::pair<std::int64_t, std::int64_t>> timestep_range_;
  std::optional<std::int64_t> expected_timestep_stride_;
  bool hash_prefix_ = false;
  bool clean_eof_ = false;
  std::uint64_t last_good_hash_ = 0;
  std::uint64_t attempt_hash_ = 0;

  // id -> idx mapping (Level-2 optimization). Dense vector if ids are reasonably dense, else hash.
  bool use_dense_map_ = true;
  std::vector<int> id2idx_;
  std::unordered_map<std::int64_t, std::size_t> id2idx_hash_;

  std::vector<std::int64_t> ids_first_;
  std::vector<int> types_first_;
  std::vector<std::int64_t> molecules_first_;
  std::vector<std::uint8_t> seen_in_frame_;
  ColSpec col_;

  // Extra scalar fields: resolved to a stable field_id in the reader-owned schema.
  struct ExtraSpec { std::string name; std::size_t fid = 0; int col = -1; };
  std::vector<ExtraSpec> extra_specs_;
  std::vector<int> extra_slot_by_col_; // size = ncols, value = slot index or -1

  // Reader-owned schema for extra per-atom fields.
  FieldSchema extra_schema_;

  // Schema validation: we assume a stable ATOMS header across frames.
  // If it changes (column names/order), we fail fast to avoid silent data corruption.
  bool atoms_fields_set_ = false;
  std::vector<std::string> atoms_fields_first_; // full field list in order, excluding "ITEM: ATOMS"

  // Core field presence in the FIRST frame's ATOMS header.
  // Even when allow_header_change_ is true, these must remain consistent.
  bool first_has_type_ = false;
  bool first_has_mol_ = false;

  bool read_line_(std::string& line);
  bool read_header_(Frame& frame);
  bool read_box_(Frame& frame, const std::string& header_line);
  void parse_atoms_header_(const std::string& atoms_header_line);
  void build_id_map_();

  std::size_t lookup_idx_(std::int64_t id) const;
};

} // namespace pilots
