#pragma once

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace pilots {

// Signed integration steps may start below zero. Check before subtracting.
inline std::int64_t checked_timestep_delta(std::int64_t later, std::int64_t earlier) {
  if (later <= earlier) {
    throw std::runtime_error("timesteps must be strictly increasing: " +
                             std::to_string(earlier) + " followed by " + std::to_string(later));
  }
  if (earlier < 0 && later > std::numeric_limits<std::int64_t>::max() + earlier) {
    throw std::runtime_error("timestep span exceeds the signed 64-bit range: " +
                             std::to_string(earlier) + " to " + std::to_string(later));
  }
  return later - earlier;
}

} // namespace pilots
