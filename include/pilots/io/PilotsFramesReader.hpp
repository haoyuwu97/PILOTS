#pragma once

#include <cstdint>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "pilots/io/TrajectoryReader.hpp"

namespace pilots {

// Offline sequential reader of the versioned engine-neutral PILOTS_FRAMESET
// text format. Frame positions and box lengths are returned in angstroms.
// Only a successful next() publishes a new frame boundary.
class PilotsFramesReader final : public ITrajectoryReader {
public:
  explicit PilotsFramesReader(const std::string& path);

  bool next(Frame& frame) override;
  std::uint64_t tell_offset() const override { return last_frame_end_; }
  const ReaderMetadata& metadata() const override { return metadata_; }
  void set_expected_timestep_stride(std::int64_t stride) override;

private:
  std::ifstream input_;
  ReaderMetadata metadata_;
  FieldSchema schema_;
  double scale_ = 1.0;
  bool has_mol_ = false;
  std::string line_;
  std::vector<std::string_view> fields_;
  std::size_t line_number_ = 0;
  std::uint64_t bytes_read_ = 0;
  std::uint64_t last_frame_end_ = 0;
  bool failed_ = false;
  std::optional<std::int64_t> expected_stride_;
  std::optional<std::int64_t> first_step_, previous_step_;
  std::unordered_map<std::int64_t, std::size_t> index_;
  std::vector<std::int64_t> ids_, molecules_;
  std::vector<int> types_;
  std::vector<unsigned char> seen_;

  std::runtime_error error(const std::string& detail) const;
  bool read_line();
  void require_line(const char* kind);
  std::string header_value(std::string_view name);
  void read_header();
  bool read_frame(Frame& frame);
  double number(std::string_view value, const char* name) const;
  double length(std::string_view value, const char* name) const;
  template <typename Integer>
  Integer integer(std::string_view value, const char* name) const;
};

} // namespace pilots
