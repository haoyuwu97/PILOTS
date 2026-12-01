#include "pilots/alg/neighbor/ContactGraphBuilder.hpp"
#include "pilots/io/LammpsDumpReader.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;
using Point = std::array<double, 3>;

namespace {

double squared_norm(const Point& v) {
  return v[0]*v[0] + v[1]*v[1] + v[2]*v[2];
}

void check(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

void close(double found, double expected, const std::string& context) {
  if (!std::isfinite(found) || std::abs(found - expected) > 2e-9) {
    throw std::runtime_error(context + ": expected " + std::to_string(expected) +
                             ", found " + std::to_string(found));
  }
}

// Independent Cartesian lattice construction for the following manufactured cells.
Point lattice(const pilots::Box& b, double i, double j, double k) {
  return {i*(b.xhi-b.xlo) + j*b.xy + k*b.xz, j*(b.yhi-b.ylo) + k*b.yz, k*(b.zhi-b.zlo)};
}

pilots::Box make_cell(double xy, double xz, double yz) {
  pilots::Box b;
  b.xlo = 1; b.xhi = 11;
  b.ylo = -2; b.yhi = 4;
  b.zlo = 5; b.zhi = 13;
  b.xy = xy; b.xz = xz; b.yz = yz;
  b.triclinic = xy != 0 || xz != 0 || yz != 0;
  return b;
}

void check_contact() {
  const auto b = make_cell(4, 0, 0);
  const Point a{0, 0, 0}, p{4, 2.88, 0};
  const auto image = b.min_image_displacement(a, p);
  close(std::sqrt(squared_norm(image)), 3.12, "skew contact distance");
  close(image[0], 0, "unique image x");
  close(image[1], -3.12, "unique image y");
  // A fixed 27-image neighborhood is insufficient in an anisotropic skew cell.
  // For |j| >= 4 the y separation alone exceeds 3; among |j| <= 3 only j=3 gives x=0.
  auto thin = make_cell(13, 0, 0);
  thin.xhi = thin.xlo + 100;
  thin.yhi = thin.ylo + 1;
  const auto farther_image = thin.min_image_displacement(a, Point{39, 0, 0});
  close(squared_norm(farther_image), 9, "nearest image is three lateral translations away");
}

void check_against_enumeration() {
  const std::array cells{make_cell(0, 0, 0), make_cell(4, -3, 2), make_cell(-4, 3, -2)};
  for (const auto& b : cells) {
    for (double s : {-0.49, -0.25, 0.0, 0.48, 0.5}) {
      for (double t : {-0.47, -0.1, 0.21, 0.49}) {
        for (double u : {-0.49, 0.0, 0.31, 0.5}) {
          // Each fractional component is <= 0.5 in magnitude. The zero-shift
          // candidate is shorter than 11. Any closer candidate has |u-k|<11/8,
          // |t-j|<(11+2*11/8)/6 and |s-i|<(11+4*(11+2*11/8)/6+3*11/8)/10.
          // Thus all minimizing integer shifts occur within this fixed cube.
          double expected = std::numeric_limits<double>::infinity();
          for (int i = -4; i <= 4; ++i)
            for (int j = -4; j <= 4; ++j)
              for (int k = -4; k <= 4; ++k)
                expected = std::min(expected, squared_norm(lattice(b, s-i, t-j, u-k)));
          // Use a distant periodic copy to exercise already-unwrapped trajectories.
          const Point start{-17.25, 85.0, -4.0};
          auto end = lattice(b, s + 130, t - 35, u + 74);
          for (std::size_t n = 0; n < 3; ++n) end[n] += start[n];
          close(squared_norm(b.min_image_displacement(start, end)), expected, "image enumeration");
          close(squared_norm(b.min_image_displacement(end, start)), expected, "reversed displacement");
        }
      }
    }
  }
}

const std::string bounds = "xy xz yz pp pp pp\n-1 +15 +4\n-3 4 -2\n5 13 -1\n";

std::string frame(int step, const std::string& box, const std::string& rows) {
  return "ITEM: TIMESTEP\n" + std::to_string(step) + "\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS " +
         box + "ITEM: ATOMS id x y z ix iy iz\n" + rows;
}

void write_text(const fs::path& path, const std::string& text) {
  std::ofstream out(path, std::ios::binary);
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out << text;
  out.close();
}

void check_reader_and_graph(const fs::path& path) {
  const std::string rows = "7 +1 -2 +5 0 0 0\n3 5 0.88 5 -1 2 -2\n";
  const std::string reversed = "3 5 0.88 5 -1 2 -2\n7 1 -2 5 1 0 0\n";
  write_text(path, frame(0, bounds, rows) + frame(5, bounds, reversed));
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  for (int step : {0, 5}) {
    check(reader.next(data) && data.timestep == step, "missing tilted frame");
    check(data.box.triclinic, "tilted box tagged as orthogonal");
    close(data.box.xlo, 1, "corrected x origin");
    close(data.box.ylo, -2, "corrected y origin");
    close(data.box.lx(), 10, "corrected lx");
    close(data.box.ly(), 6, "corrected ly");
    check(data.id.at(0) == 7 && data.id.at(1) == 3, "reordered persistent IDs");
    close(data.xu[0], step == 0 ? 1 : 11, "id 7 x");
    close(data.xu[1], 7, "id 3 x with signed images");
    close(data.yu[1], 14.88, "id 3 y with signed images");
    close(data.zu[1], -11, "id 3 z with signed images");
    const pilots::alg::geom::GeometryView geo(data.xu, data.yu, data.zu, data.box);
    const std::array<std::size_t, 2> indices{0, 1};
    using pilots::alg::neighbor::build_contact_graph_naive;
    check(build_contact_graph_naive(geo, indices, 3.2).edge_list.edge_count() == 1,
          "contact at 3.12 lost");
    check(build_contact_graph_naive(geo, indices, 3.0).edge_list.edge_count() == 0,
          "contact beyond the cutoff admitted");
  }
  check(!reader.next(data), "spurious extra frame");
}

void check_rejection(const fs::path& path, const std::string& box,
                     const std::string& second_rows = "7 1 -2 5 0 0 0\n3 5 0.88 5 -1 2 -2\n") {
  const auto good = frame(0, bounds, "7 1 -2 5 0 0 0\n3 5 0.88 5 -1 2 -2\n");
  write_text(path, good + frame(5, box, second_rows));
  pilots::LammpsDumpReader reader(path.string());
  pilots::Frame data;
  check(reader.next(data), "valid prefix rejected");
  try {
    reader.next(data);
  } catch (const std::runtime_error&) {
    check(reader.tell_offset() == good.size(), "invalid box advanced checkpoint offset");
    return;
  }
  throw std::runtime_error("unsupported or malformed frame accepted: " + box + second_rows);
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 2) return 2;
  try {
    check_contact();
    check_against_enumeration();
    fs::path dir;
    for (unsigned n = 0; ; ++n) {
      dir = fs::path(argv[1]) / ("pilots-periodic-geometry-" + std::to_string(n));
      if (fs::create_directory(dir)) break;
    }
    const auto path = dir / "geometry.dump";
    check_reader_and_graph(path);
    check_rejection(path, "pp ff pp\n0 10\n0 6\n0 8\n");
    check_rejection(path, "abc origin pp pp pp\n10 0 0 1\n4 6 0 -2\n-2 -1 8 5\n");
    check_rejection(path, "xy pp pp pp\n-1 15 4\n-3 4 -2\n5 13 -1\n");
    check_rejection(path, "pp pp pp\n0 10\n0 nan\n0 8\n");
    check_rejection(path, "xy xz yz pp pp pp\n0 3 4\n0 6 0\n0 8 0\n");
    check_rejection(path, bounds, "7 +-1 -2 5 0 0 0\n3 5 0.88 5 -1 2 -2\n");
    check_rejection(path, bounds, "7 nan -2 5 0 0 0\n3 5 0.88 5 -1 2 -2\n");
    check_rejection(path, bounds, "7 1 -2junk 5 0 0 0\n3 5 0.88 5 -1 2 -2\n");
    fs::remove(path);
    fs::remove(dir);
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
