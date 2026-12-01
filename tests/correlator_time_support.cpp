#include "pilots/correlate/ExactCorrelatorT6.hpp"
#include "pilots/correlate/MultiTauCorrelatorT6.hpp"
#include "pilots/correlate/T6AvgOp.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct SquaredDisplacement {
  pilots::Tensor6 operator()(const pilots::T6Slot& a, const pilots::T6Slot& b) const {
    pilots::Tensor6 value;
    const double dx = a.xx[0] - b.xx[0];
    value.xx() = dx * dx;
    return value;
  }
};

using Exact = pilots::ExactCorrelatorT6<SquaredDisplacement>;
using MultiTau = pilots::MultiTauCorrelatorT6<SquaredDisplacement, pilots::T6AvgOp>;

void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

template <typename F>
void rejects(F operation, const std::string& reason) {
  try {
    operation();
  } catch (const std::runtime_error& error) {
    if (std::string(error.what()).find(reason) != std::string::npos) return;
    throw;
  }
  throw std::runtime_error("Expected rejection: " + reason);
}

void add(pilots::ICorrelatorT6& c, std::int64_t timestep, double x) {
  const std::array<double, 1> pos{x}, zero{0};
  c.push(timestep, pos, zero, zero, zero, zero, zero);
}

Exact::Options options(pilots::LagAxis axis) {
  Exact::Options o;
  o.axis = axis;
  o.dt = 0.5;
  o.window_frames = 4;
  o.timebin_width = 0.5;
  return o;
}

void check_irregular(pilots::LagAxis axis, bool merge) {
  auto o = options(axis);
  o.bin_merge = merge;
  o.min_pairs_per_bin = merge ? 4 : 0;
  Exact full(1, o, {}), restarted(1, o, {});
  full.start();
  restarted.start();
  add(full, 0, 0);
  add(full, 1, 1);
  add(full, 3, 3);
  std::stringstream checkpoint;
  full.save_state(checkpoint);
  restarted.load_state(checkpoint);
  add(full, 4, 4);
  add(restarted, 4, 4);

  const auto s = full.finalize();
  const auto r = restarted.finalize();
  require(s.count_pairs == r.count_pairs && s.min_dtimestep == r.min_dtimestep &&
          s.max_dtimestep == r.max_dtimestep && s.value_xx == r.value_xx &&
          s.time == r.time, "lost time support on restart");
  if (axis == pilots::LagAxis::Frame) {
    require(s.count_pairs == std::vector<std::uint64_t>{3,2,1}, "ordinal counts");
    require(s.min_dtimestep == std::vector<std::int64_t>{1,3,4} &&
            s.max_dtimestep == std::vector<std::int64_t>{2,3,4}, "ordinal time support");
    require(s.value_xx.front() == 2.0 && s.time.front() == 2.0/3.0, "ordinal MSD and mean time");
  } else if (!merge) {
    require(s.count_pairs == std::vector<std::uint64_t>{2,1,2,1}, "physical lag counts");
    require(s.min_dtimestep == std::vector<std::int64_t>{1,2,3,4} &&
            s.min_dtimestep == s.max_dtimestep, "physical lag support");
    require(s.value_xx == std::vector<double>{1,4,9,16}, "fixed-duration MSD");
  } else {
    require(s.count_pairs == std::vector<std::uint64_t>{6}, "merged counts");
    require(s.min_dtimestep.front() == 1 && s.max_dtimestep.front() == 4, "merged time support");
    require(std::abs(s.value_xx.front() - 40.0/6) < 1e-14, "merged MSD");
  }
}

void check_extreme(pilots::ICorrelatorT6& c) {
  constexpr auto lo = std::numeric_limits<std::int64_t>::min();
  c.start();
  add(c, lo, 0);
  rejects([&]{ add(c, lo, 1); }, "strictly increasing");
  add(c, lo + 1, 2);
  rejects([&]{ add(c, lo, 3); }, "strictly increasing");
  rejects([&]{ add(c, 0, 3); }, "timestep span");
  add(c, lo + 2, 4);
  const auto s = c.finalize();
  require(s.count_pairs == std::vector<std::uint64_t>{2,1} &&
          s.value_xx == std::vector<double>{4,16}, "INT64_MIN is a real origin");
}
}

int main() {
  check_irregular(pilots::LagAxis::Frame, false);
  check_irregular(pilots::LagAxis::Timestep, false);
  check_irregular(pilots::LagAxis::TimeBin, false);
  check_irregular(pilots::LagAxis::TimeBin, true);
  auto o = options(pilots::LagAxis::Frame);
  Exact e(1, o, {});
  check_extreme(e);
  MultiTau::Options m;
  m.dt = 0.5;
  m.channels = 4;
  m.levels = 2;
  MultiTau mt(1, m, {}, {});
  check_extreme(mt);
  o.axis = pilots::LagAxis::TimeBin;
  o.timebin_width = 1e-30;
  Exact too_many_bins(1, o, {});
  too_many_bins.start();
  add(too_many_bins, 0, 0);
  rejects([&]{ add(too_many_bins, 1, 1); }, "timebin index");
}
