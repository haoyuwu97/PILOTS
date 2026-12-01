#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace pilots {

struct Box {
  double xlo = 0.0, xhi = 0.0;
  double ylo = 0.0, yhi = 0.0;
  double zlo = 0.0, zhi = 0.0;
  // Tilt factors (triclinic)
  double xy = 0.0, xz = 0.0, yz = 0.0;
  bool triclinic = false;

  double lx() const { return xhi - xlo; }
  double ly() const { return yhi - ylo; }
  double lz() const { return zhi - zlo; }

  void validate() const {
    const double Lx = lx();
    const double Ly = ly();
    const double Lz = lz();
    if (!(Lx > 0.0 && Ly > 0.0 && Lz > 0.0) ||
        !std::isfinite(Lx) || !std::isfinite(Ly) || !std::isfinite(Lz)) {
      throw std::runtime_error("Box: cell lengths must be finite and positive");
    }
    if (!std::isfinite(xy) || !std::isfinite(xz) || !std::isfinite(yz)) {
      throw std::runtime_error("Box: cell tilt factors must be finite");
    }
  }

  // Unwrap (x,y,z) using image flags. Works for orthorhombic and triclinic boxes.
  std::array<double,3> unwrap(double x, double y, double z,
                              std::int64_t ix, std::int64_t iy, std::int64_t iz) const {
    validate();

    const double Lx = lx();
    const double Ly = ly();
    const double Lz = lz();

    if (!triclinic) {
      return {x + static_cast<double>(ix) * Lx,
              y + static_cast<double>(iy) * Ly,
              z + static_cast<double>(iz) * Lz};
    }

    // LAMMPS triclinic unwrapping using tilt factors:
    // x' = x + ix*Lx + iy*xy + iz*xz
    // y' = y + iy*Ly + iz*yz
    // z' = z + iz*Lz
    return {x + static_cast<double>(ix) * Lx + static_cast<double>(iy) * xy + static_cast<double>(iz) * xz,
            y + static_cast<double>(iy) * Ly + static_cast<double>(iz) * yz,
            z + static_cast<double>(iz) * Lz};
  }

  // Convert a Cartesian point to fractional coordinates (lambda) without wrapping.
  // For triclinic: r = origin + H * lambda, H = [[Lx, xy, xz],[0, Ly, yz],[0,0,Lz]].
  std::array<double,3> to_lambda(double x, double y, double z) const {
    validate();

    const double rx = x - xlo;
    const double ry = y - ylo;
    const double rz = z - zlo;

    const double Lx = lx();
    const double Ly = ly();
    const double Lz = lz();

    if (!triclinic) {
      return {rx / Lx, ry / Ly, rz / Lz};
    }

    const double u = rz / Lz;
    const double t = (ry - u * yz) / Ly;
    const double s = (rx - t * xy - u * xz) / Lx;
    return {s, t, u};
  }

  // Convert fractional coordinates (lambda) to Cartesian.
  std::array<double,3> from_lambda(double s, double t, double u) const {
    validate();

    const double Lx = lx();
    const double Ly = ly();
    const double Lz = lz();

    if (!triclinic) {
      return {xlo + s * Lx, ylo + t * Ly, zlo + u * Lz};
    }

    const double x = xlo + s * Lx + t * xy + u * xz;
    const double y = ylo + t * Ly + u * yz;
    const double z = zlo + u * Lz;
    return {x, y, z};
  }

  // Wrap a Cartesian point back into the primary box (lambda in [0,1)).
  std::array<double,3> wrap(double x, double y, double z) const {
    auto lam = to_lambda(x, y, z);
    lam[0] -= std::floor(lam[0]);
    lam[1] -= std::floor(lam[1]);
    lam[2] -= std::floor(lam[2]);
    return from_lambda(lam[0], lam[1], lam[2]);
  }

  // Minimum-image displacement vector from r1 to r2 (r2 - r1) with PBC.
  std::array<double,3> min_image_displacement(double x1, double y1, double z1,
                                              double x2, double y2, double z2) const {
    validate();

    const double Lx = lx();
    const double Ly = ly();
    const double Lz = lz();

    if (!triclinic || (xy == 0 && xz == 0 && yz == 0)) {
      auto shortest = [](double a, double b, double length) {
        const double d = b - a;
        if (std::abs(d) <= 0.5 * length) return d;
        if (!std::isfinite(a) || !std::isfinite(b))
          throw std::runtime_error("Box: nonfinite Cartesian displacement");
        return std::remainder(std::remainder(b, length) - std::remainder(a, length), length);
      };
      return {shortest(x1, x2, Lx), shortest(y1, y2, Ly), shortest(z1, z2, Lz)};
    }

    // Restricted triclinic H has columns (Lx,0,0), (xy,Ly,0), (xz,yz,Lz).
    // The parallelepiped obtained by rounding fractional coordinates need
    // not be the Voronoi cell. Search lattice planes inside the distance of
    // an initial nearest-plane image; x is solved analytically in each row.
    using Real = long double;
    const Real dy = Real(y2) - y1, dz = Real(z2) - z1;
    if (!std::isfinite(x1) || !std::isfinite(x2) || !std::isfinite(dy) || !std::isfinite(dz))
      throw std::runtime_error("Box: nonfinite Cartesian displacement");
    auto nearest_plane = [](Real value, Real spacing) {
      const Real q = value / spacing;
      // The integer plane index and an adjacent half-integer must both be
      // representable. Reconstructing cross-axis shear outside this range
      // would risk silently losing a lattice translation.
      if (std::abs(q) >= std::ldexp(Real(1), std::numeric_limits<Real>::digits - 1))
        throw std::runtime_error("Box: triclinic image index exceeds numerical precision");
      return std::round(q);
    };

    // Reduce before subtracting. For a far unwrapped point, x minus a
    // small shear can round to x, even when the shear changes its image.
    auto periodic_difference = [](Real b, Real a, Real period) {
      return std::remainder(std::remainder(b, period) - std::remainder(a, period), period);
    };
    auto subtract_image = [&](Real value, Real index, Real tilt, Real period) {
      if (index == 0 || tilt == 0) return std::remainder(value, period);
      const Real shift = index * tilt;
      if (!std::isfinite(shift))
        throw std::runtime_error("Box: triclinic shear translation overflows");
      const Real shift_error = std::fma(index, tilt, -shift);
      return periodic_difference(periodic_difference(value, shift, period), shift_error, period);
    };
    // Select the copy of an accurate modular residue near the estimated
    // nearest-plane residual. This preserves small transverse differences
    // when the original Cartesian values span many cells.
    auto matching_residue = [](Real residue, Real estimate, Real period) {
      return std::fma(std::round((estimate - residue) / period), period, residue);
    };

    // Equivalent basis with the off-diagonal entries reduced by earlier columns.
    const Real bx = std::remainder(Real(xy), Real(Lx));
    const Real cy_shift = nearest_plane(yz, Ly);
    const Real cy = std::fma(-cy_shift, Real(Ly), Real(yz));
    const Real cx = subtract_image(xz, cy_shift, bx, Lx);
    const Real nz = nearest_plane(dz, Lz);
    const Real z0 = matching_residue(periodic_difference(z2, z1, Lz),
                                      std::fma(-nz, Real(Lz), dz), Lz);
    const Real y_at_z = std::fma(-nz, cy, dy);
    const Real ny = nearest_plane(y_at_z, Ly);
    const Real y0 = matching_residue(subtract_image(periodic_difference(y2, y1, Ly), nz, cy, Ly),
                                      std::fma(-ny, Real(Ly), y_at_z), Ly);
    const Real x_at_z = subtract_image(periodic_difference(x2, x1, Lx), nz, cx, Lx);
    const Real x0 = subtract_image(x_at_z, ny, bx, Lx);

    // Every nonzero lattice vector has length at least min(Lx,Ly,Lz):
    // consider its highest-index nonzero lattice coefficient. A residual
    // inside half that distance is already the unique nearest image.
    Real radius = std::hypot(x0, y0, z0);
    if (!std::isfinite(radius)) throw std::runtime_error("Box: nonfinite triclinic image radius");
    if (radius < Real(0.5) * std::min({Real(Lx), Real(Ly), Real(Lz)}))
      return {double(x0), double(y0), double(z0)};

    // Canonicalize the sign so an exact tie returns opposite vectors when
    // the atom order is reversed. Keep the initial candidate on an equal norm.
    const Real sign = (x0 < 0 || (x0 == 0 && (y0 < 0 || (y0 == 0 && z0 < 0)))) ? -1 : 1;
    std::array<Real,3> best{sign*x0, sign*y0, sign*z0};

    // Visit a plane near the centre first, then progressively farther in each
    // direction. Stop each direction when its partial distance exceeds radius.
    // Refuse pathological cells that exceed the work bound, never return an
    // unverified nearest image. This avoids unbounded loops for flat cells.
    unsigned probes = 0;
    auto enumerate = [&probes](auto visit) {
      auto probe = [&](int offset) {
        if (++probes > 1000000)
          throw std::runtime_error("Box: triclinic closest-image search exceeds one million probes");
        return visit(offset);
      };
      probe(0);
      bool left = true, right = true;
      for (int n = 1; left || right; ++n) {
        if (left) left = probe(-n);
        if (right) right = probe(n);
      }
    };
    enumerate([&](int iz) {
      const Real z = std::fma(-Real(iz), Real(Lz), sign*z0);
      if (std::abs(z) > radius) return false;
      const Real y_base = std::fma(-Real(iz), cy, sign*y0);
      const Real j = nearest_plane(y_base, Ly);
      const Real y_center = std::fma(-j, Real(Ly), y_base);
      const Real x_base = std::fma(-Real(iz), cx, sign*x0);
      const Real x_center = std::remainder(std::fma(-j, bx, x_base), Real(Lx));
      enumerate([&](int iy) {
        const Real y = std::fma(-Real(iy), Real(Ly), y_center);
        if (std::hypot(y, z) > radius) return false;
        const Real x = std::remainder(std::fma(-Real(iy), bx, x_center), Real(Lx));
        const Real norm = std::hypot(x, y, z);
        if (norm < radius) {
          radius = norm;
          best = {x, y, z};
        }
        return true;
      });
      return true;
    });
    return {double(sign*best[0]), double(sign*best[1]), double(sign*best[2])};
  }

  std::array<double,3> min_image_displacement(const std::array<double,3>& r1,
                                              const std::array<double,3>& r2) const {
    return min_image_displacement(r1[0], r1[1], r1[2], r2[0], r2[1], r2[2]);
  }
};

} // namespace pilots
