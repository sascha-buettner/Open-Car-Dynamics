// Copyright 2026 TUM Autonomous Motorsport
#pragma once
// The simulator's table lookups (ocd_vehicle_dynamics_double_track suspension_table_2d.hpp, suspension_lookup.hpp),
// templated on the scalar: the knot interval is chosen on the value, the interpolation (and the analytic derivative
// the simulator uses as a force lever) is evaluated in the scalar type.

#include <algorithm>
#include <utility>
#include <vector>

#include "ocd_flagship_ad_cpp/common.hpp"

namespace tam::ocd::flagship_ad
{
template <class T>
struct MapValue
{
  T value, dq, ds;
};

/// Monotone cubic Hermite in q over the knots x of column 'offset' of y (harmonic-mean tangents, 0 at a sign change
/// of the secants), linear extrapolation: (value, d/dq).
template <class T>
std::pair<T, T> map_column(const T & q, const std::vector<double> & x, const std::vector<double> & y, size_t offset)
{
  auto sec = [&](size_t i) { return (y[offset + i + 1] - y[offset + i]) / (x[i + 1] - x[i]); };
  auto tangent = [&](size_t i) {
    if (i == 0) return sec(0);
    if (i + 1 == x.size()) return sec(i - 1);
    const double a = sec(i - 1), b = sec(i);
    return a * b <= 0. ? 0. : 2 * a * b / (a + b);
  };
  const double qv = value(q);
  if (qv < x.front()) return {T(y[offset] + tangent(0) * (q - x.front())), T(tangent(0))};
  if (qv > x.back())
    return {T(y[offset + x.size() - 1] + tangent(x.size() - 1) * (q - x.back())), T(tangent(x.size() - 1))};
  const size_t h = std::clamp<size_t>(std::upper_bound(x.begin(), x.end(), qv) - x.begin(), 1, x.size() - 1),
               l = h - 1;
  const double dx = x[h] - x[l], m0 = tangent(l), m1 = tangent(h), yl = y[offset + l], yh = y[offset + h];
  const T t = (q - x[l]) / dx;
  const T t2 = t * t, t3 = t2 * t;
  return {(2 * t3 - 3 * t2 + 1) * yl + (t3 - 2 * t2 + t) * dx * m0 + (-2 * t3 + 3 * t2) * yh + (t3 - t2) * dx * m1,
          ((6 * t2 - 6 * t) * yl + (3 * t2 - 4 * t + 1) * dx * m0 + (-6 * t2 + 6 * t) * yh + (3 * t2 - 2 * t) * dx * m1) /
            dx};
}

/// Coupled jounce (q) / rack (s) map: Hermite in q, linear in s (t clamped to the knots; d/ds 0 outside).
template <class T>
MapValue<T> suspension_map(const T & q, const T & s, const std::vector<double> & x, const std::vector<double> & ss,
                           const std::vector<double> & y)
{
  const double sv = value(s);
  const size_t hi = std::clamp<size_t>(std::upper_bound(ss.begin(), ss.end(), sv) - ss.begin(), 1, ss.size() - 1),
               lo = hi - 1;
  const double ds = ss[hi] - ss[lo];
  T t = (s - ss[lo]) / ds;
  if (value(t) < 0.0) t = T(0.0);
  if (value(t) > 1.0) t = T(1.0);
  const auto a = map_column(q, x, y, lo * x.size()), b = map_column(q, x, y, hi * x.size());
  return {a.first + t * (b.first - a.first), a.second + t * (b.second - a.second),
          (sv < ss.front() || sv > ss.back()) ? T(0.0) : T((b.first - a.first) / ds)};
}

/// Piecewise-linear lookup, constant outside the knots: (value, slope).
template <class T>
std::pair<T, T> suspension_lookup(const T & q, const std::vector<double> & x, const std::vector<double> & y)
{
  const double qv = value(q);
  if (qv < x.front()) return {T(y.front()), T(0.0)};
  if (qv > x.back()) return {T(y.back()), T(0.0)};
  const size_t h = std::clamp<size_t>(std::upper_bound(x.begin(), x.end(), qv) - x.begin(), 1, x.size() - 1);
  const double slope = (y[h] - y[h - 1]) / (x[h] - x[h - 1]);
  return {y[h - 1] + slope * (q - x[h - 1]), T(slope)};
}

/// Monotone cubic Hermite lookup with linear extrapolation: (value, slope).
template <class T>
std::pair<T, T> suspension_smooth_lookup(const T & q, const std::vector<double> & x, const std::vector<double> & y)
{
  return map_column(q, x, y, 0);
}

/// Piecewise-linear interpolation with linear extrapolation (numerical::interp style used by the damper curves).
template <class T>
T interp_linear_extrap(const T & q, const std::vector<double> & x, const std::vector<double> & y)
{
  const double qv = value(q);
  size_t h = std::upper_bound(x.begin(), x.end(), qv) - x.begin();
  h = std::clamp<size_t>(h, 1, x.size() - 1);
  const double slope = (y[h] - y[h - 1]) / (x[h] - x[h - 1]);
  return y[h - 1] + slope * (q - x[h - 1]);
}

/// Small fixed-size 3-vector / matrix algebra in T.
template <class T>
struct Vec3
{
  T x{0.0}, y{0.0}, z{0.0};
};
template <class T>
inline Vec3<T> normalized(const Vec3<T> & v)
{
  using std::sqrt;
  const T n = sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
  return {v.x / n, v.y / n, v.z / n};
}
/// R_y(theta) R_x(phi) v (Eigen AngleAxis(theta, Y) * AngleAxis(phi, X)).
template <class T>
inline Vec3<T> rot_body(const T & theta, const T & phi, const Vec3<T> & v)
{
  using std::cos;
  using std::sin;
  const T cp = cos(phi), sp = sin(phi), ct = cos(theta), st = sin(theta);
  // R_x(phi) v
  const T y1 = cp * v.y - sp * v.z, z1 = sp * v.y + cp * v.z;
  // R_y(theta)
  return {ct * v.x + st * z1, y1, -st * v.x + ct * z1};
}
/// R_z(angle) v with a constant angle.
template <class T>
inline Vec3<T> rot_z(double angle, const Vec3<T> & v)
{
  const double c = std::cos(angle), s = std::sin(angle);
  return {c * v.x - s * v.y, s * v.x + c * v.y, v.z};
}
}  // namespace tam::ocd::flagship_ad
