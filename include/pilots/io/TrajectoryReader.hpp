#pragma once

#include <cstddef>
#include <csignal>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>

#include "pilots/core/Frame.hpp"

namespace pilots {

class IniConfig;

// Describes the source as read, and the coordinate length unit delivered to measures.
// Empty strings and absent step_seconds indicate that the source does not declare them.
struct ReaderMetadata {
  std::string source_length_unit;
  std::string analysis_length_unit;
  std::string coordinates;
  std::string model_id;
  std::string parent_id;
  std::string protocol_id;
  std::optional<double> step_seconds;
  std::map<int, std::string> species;
  std::string metadata_source;
  std::string source_units_style;
  std::string source_time_unit;
  std::optional<double> source_timestep;
};

class ITrajectoryReader {
public:
  virtual ~ITrajectoryReader() = default;

  // Supply complete frames in chronological order with stable atom identity.
  // Return false on clean EOF. Invalid/incomplete offline input must throw.
  virtual bool next(Frame& frame) = 0;
  virtual std::uint64_t tell_offset() const = 0;
  // Metadata (including step_seconds) is available after open and stable for the life of the reader.
  virtual const ReaderMetadata& metadata() const = 0;

  // Optional capabilities. The defaults refuse unsupported requests.
  virtual void set_follow(bool enable, int poll_ms = 200);
  virtual void set_allow_header_change(bool enable);
  virtual void set_expected_timestep_stride(std::int64_t stride);
  virtual void set_stop_flag(const volatile std::sig_atomic_t*) {}
  // Count without disturbing the current cursor. May require an extra input pass.
  virtual std::size_t count_frames() const;
  // Runner's checkpoint protocol uses a regular file, raw byte offsets and an
  // append-only prefix digest. An adapter opting in must implement all three hooks.
  virtual bool supports_checkpoint() const { return false; }
  virtual void enable_prefix_hash();
  virtual std::uint64_t prefix_hash() const;
  virtual void seek_verified_prefix(std::uint64_t offset,
                                    std::optional<std::uint64_t> expected_digest,
                                    std::int64_t first_timestep, std::int64_t last_timestep);
};

class ReaderRegistry {
public:
  using Factory = std::function<std::unique_ptr<ITrajectoryReader>(const std::string& path)>;
  using ConfiguredFactory = std::function<std::unique_ptr<ITrajectoryReader>(
      const std::string& path, const IniConfig* config)>;

  static ReaderRegistry& instance();
  void add(std::string format, Factory factory);
  void add_configured(std::string format, ConfiguredFactory factory);
  std::unique_ptr<ITrajectoryReader> open(const std::string& format, const std::string& path) const;
  std::unique_ptr<ITrajectoryReader> open(const std::string& format, const std::string& path,
                                          const IniConfig* config) const;

private:
  ReaderRegistry();
  mutable std::mutex mutex_;
  std::map<std::string, ConfiguredFactory> factories_;
};

} // namespace pilots
