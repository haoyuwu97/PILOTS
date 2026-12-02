#include "pilots/io/TrajectoryReader.hpp"

#include <stdexcept>
#include <utility>

#include "pilots/config/IniConfig.hpp"
#include "pilots/io/LammpsDumpReader.hpp"
#include "pilots/io/PilotsFramesReader.hpp"

namespace pilots {

void ITrajectoryReader::set_follow(bool enable, int) {
  if (enable) throw std::runtime_error("selected trajectory reader does not support follow mode");
}

void ITrajectoryReader::set_allow_header_change(bool enable) {
  if (enable) throw std::runtime_error("selected trajectory reader does not support allow_header_change");
}

void ITrajectoryReader::set_expected_timestep_stride(std::int64_t) {
  throw std::runtime_error("selected trajectory reader does not support expected_timestep_stride");
}

std::size_t ITrajectoryReader::count_frames() const {
  throw std::runtime_error("selected trajectory reader requires an explicit frame_end for this measure");
}

void ITrajectoryReader::enable_prefix_hash() {
  throw std::runtime_error("selected trajectory reader cannot checkpoint the source prefix");
}

std::uint64_t ITrajectoryReader::prefix_hash() const {
  throw std::runtime_error("selected trajectory reader cannot hash the source prefix");
}

void ITrajectoryReader::seek_verified_prefix(std::uint64_t, std::optional<std::uint64_t>,
                                             std::int64_t, std::int64_t) {
  throw std::runtime_error("selected trajectory reader cannot resume from a checkpoint");
}

ReaderRegistry& ReaderRegistry::instance() {
  static ReaderRegistry registry;
  return registry;
}

ReaderRegistry::ReaderRegistry() {
  add("lammps", [](const std::string& path) { return std::make_unique<LammpsDumpReader>(path); });
  add_configured("lammps_metadata_v1", [](const std::string& path, const IniConfig* config) {
    if (!config) throw std::invalid_argument("lammps_metadata_v1 requires a run configuration");
    return std::make_unique<LammpsDumpReader>(path, *config);
  });
  add("pilots_frames_v1", [](const std::string& path) { return std::make_unique<PilotsFramesReader>(path); });
}

void ReaderRegistry::add(std::string format, Factory factory) {
  if (!factory) throw std::invalid_argument("reader registration requires a factory");
  add_configured(std::move(format), [f = std::move(factory)](const std::string& path, const IniConfig*) {
    return f(path);
  });
}

void ReaderRegistry::add_configured(std::string format, ConfiguredFactory factory) {
  if (format.empty() || !factory) throw std::invalid_argument("reader registration requires a format and factory");
  std::lock_guard lock(mutex_);
  if (!factories_.emplace(format, std::move(factory)).second) {
    throw std::invalid_argument("duplicate trajectory input_format: " + format);
  }
}

std::unique_ptr<ITrajectoryReader> ReaderRegistry::open(const std::string& format,
                                                       const std::string& path) const {
  return open(format, path, nullptr);
}

std::unique_ptr<ITrajectoryReader> ReaderRegistry::open(const std::string& format,
                                                       const std::string& path, const IniConfig* config) const {
  if (config && format != "lammps_metadata_v1" &&
      (config->has_section("lammps_metadata") || config->has_section("lammps_species"))) {
    throw std::invalid_argument("[lammps_metadata] and [lammps_species] require input_format=lammps_metadata_v1");
  }
  ConfiguredFactory factory;
  {
    std::lock_guard lock(mutex_);
    const auto it = factories_.find(format);
    if (it == factories_.end()) throw std::invalid_argument("unknown trajectory input_format: " + format);
    factory = it->second;
  }
  auto reader = factory(path, config);
  if (!reader) throw std::runtime_error("reader factory returned no reader for input_format: " + format);
  return reader;
}

} // namespace pilots
