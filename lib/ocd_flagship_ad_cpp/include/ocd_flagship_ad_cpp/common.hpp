// Copyright 2026 TUM Autonomous Motorsport
#pragma once
// Scalar helpers of the differentiable flagship model: any scalar type with the arithmetic / math of double
// (double, point_mass::Dual2<N>, Dual1<N>). Every non-smooth operation of the simulator goes through these
// helpers: exact (the simulator's operation on the value, its one-sided derivative) or smooth (a C-infinity
// replacement of width eps) - selected per evaluation, so that the same code verifies against the simulator and is
// optimised.

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "ocd_point_mass_model_cpp/dual2.hpp"

namespace tam::ocd::flagship_ad
{
using point_mass::Dual2;
using point_mass::value;

/// First-order forward-mode dual number (value and N directional derivatives): sensitivities of simulations.
template <int N>
struct Dual1
{
  double v{0.0};
  std::array<double, N> g{};
  Dual1() = default;
  Dual1(double x) : v(x) {}  // NOLINT(google-explicit-constructor)
  static Dual1 variable(double x, int i)
  {
    Dual1 r(x);
    r.g[i] = 1.0;
    return r;
  }
};
template <int N>
inline double value(const Dual1<N> & a)
{
  return a.v;
}
template <int N>
inline Dual1<N> chain1(const Dual1<N> & a, double f, double df)
{
  Dual1<N> r(f);
  for (int i = 0; i < N; ++i) r.g[i] = df * a.g[i];
  return r;
}
#define FAD_D1_BINOP(op, val, ga, gb)                                                            \
  template <int N>                                                                               \
  inline Dual1<N> operator op(const Dual1<N> & a, const Dual1<N> & b)                            \
  {                                                                                              \
    Dual1<N> r(val);                                                                             \
    for (int i = 0; i < N; ++i) r.g[i] = (ga) * a.g[i] + (gb) * b.g[i];                          \
    return r;                                                                                    \
  }                                                                                              \
  template <int N>                                                                               \
  inline Dual1<N> operator op(const Dual1<N> & a, double c) { return a op Dual1<N>(c); }         \
  template <int N>                                                                               \
  inline Dual1<N> operator op(double c, const Dual1<N> & b) { return Dual1<N>(c) op b; }
FAD_D1_BINOP(+, a.v + b.v, 1.0, 1.0)
FAD_D1_BINOP(-, a.v - b.v, 1.0, -1.0)
FAD_D1_BINOP(*, a.v * b.v, b.v, a.v)
FAD_D1_BINOP(/, a.v / b.v, 1.0 / b.v, -a.v / (b.v * b.v))
#undef FAD_D1_BINOP
template <int N>
inline Dual1<N> operator-(const Dual1<N> & a)
{
  return chain1(a, -a.v, -1.0);
}
template <int N>
inline Dual1<N> & operator+=(Dual1<N> & a, const Dual1<N> & b)
{
  return a = a + b;
}
template <int N>
inline Dual1<N> & operator-=(Dual1<N> & a, const Dual1<N> & b)
{
  return a = a - b;
}
template <int N>
inline Dual1<N> & operator*=(Dual1<N> & a, const Dual1<N> & b)
{
  return a = a * b;
}
template <int N>
inline Dual1<N> & operator/=(Dual1<N> & a, const Dual1<N> & b)
{
  return a = a / b;
}
template <int N>
inline Dual1<N> sin(const Dual1<N> & a) { return chain1(a, std::sin(a.v), std::cos(a.v)); }
template <int N>
inline Dual1<N> cos(const Dual1<N> & a) { return chain1(a, std::cos(a.v), -std::sin(a.v)); }
template <int N>
inline Dual1<N> tan(const Dual1<N> & a)
{
  const double t = std::tan(a.v);
  return chain1(a, t, 1.0 + t * t);
}
template <int N>
inline Dual1<N> atan(const Dual1<N> & a) { return chain1(a, std::atan(a.v), 1.0 / (1.0 + a.v * a.v)); }
template <int N>
inline Dual1<N> asin(const Dual1<N> & a) { return chain1(a, std::asin(a.v), 1.0 / std::sqrt(1.0 - a.v * a.v)); }
template <int N>
inline Dual1<N> exp(const Dual1<N> & a)
{
  const double e = std::exp(a.v);
  return chain1(a, e, e);
}
template <int N>
inline Dual1<N> log(const Dual1<N> & a) { return chain1(a, std::log(a.v), 1.0 / a.v); }
template <int N>
inline Dual1<N> sqrt(const Dual1<N> & a)
{
  const double s = std::sqrt(a.v);
  return chain1(a, s, 0.5 / s);
}
template <int N>
inline Dual1<N> tanh(const Dual1<N> & a)
{
  const double t = std::tanh(a.v);
  return chain1(a, t, 1.0 - t * t);
}
template <int N>
inline Dual1<N> pow(const Dual1<N> & a, double p) { return chain1(a, std::pow(a.v, p), p * std::pow(a.v, p - 1.0)); }
template <int N>
inline Dual1<N> atan2(const Dual1<N> & y, const Dual1<N> & x)
{
  const double r2 = x.v * x.v + y.v * y.v;
  Dual1<N> r(std::atan2(y.v, x.v));
  for (int i = 0; i < N; ++i) r.g[i] = (x.v * y.g[i] - y.v * x.g[i]) / r2;
  return r;
}

/// asin for Dual2 (dual2.hpp has none).
template <int N>
inline Dual2<N> asin(const Dual2<N> & a)
{
  const double s = std::sqrt(1.0 - a.v * a.v);
  return point_mass::chain(a, std::asin(a.v), 1.0 / s, a.v / (s * s * s));
}

/// Exact (simulator) or smooth evaluation of the non-smooth operations.
struct Kinks
{
  bool smooth{false};
  double eps{1e-3};  // width of the smooth replacements, in the units of their argument (scaled by callers)
  // width of the drivetrain's event switches (fuel-cut lift and delay, the shift torque cut) when it differs from
  // eps (< 0: eps); optimisation models widen the shape kinks (dampers, load memory, LSD) but not these thresholds
  double event_eps{-1.0};
  Kinks event() const { return Kinks{smooth, event_eps > 0.0 ? event_eps : eps, -1.0}; }
};

template <class T>
inline T sgn(const T & x, const Kinks & k, double scale = 1.0)
{
  using std::tanh;
  if (k.smooth) return tanh(x / (k.eps * scale));
  return T(value(x) >= 0.0 ? 1.0 : -1.0);
}
template <class T>
inline T vabs(const T & x, const Kinks & k, double scale = 1.0)
{
  using std::sqrt;
  if (k.smooth) {
    const double e = k.eps * scale;
    return sqrt(x * x + e * e);
  }
  return value(x) >= 0.0 ? x : T(-x);
}
template <class T>
inline T vmax(const T & a, const T & b, const Kinks & k, double scale = 1.0)
{
  using std::sqrt;
  if (k.smooth) {
    const double e = k.eps * scale;
    const T d = a - b;
    return b + 0.5 * (d + sqrt(d * d + e * e));
  }
  return value(a) >= value(b) ? a : b;
}
template <class T>
inline T vmin(const T & a, const T & b, const Kinks & k, double scale = 1.0)
{
  return -vmax(T(-a), T(-b), k, scale);
}
template <class T>
inline T vclamp(const T & x, double lo, double hi, const Kinks & k, double scale = 1.0)
{
  return vmin(vmax(x, T(lo), k, scale), T(hi), k, scale);
}
/// copysign(m, s) with m >= 0.
template <class T>
inline T vcopysign(const T & m, const T & s, const Kinks & k, double scale = 1.0)
{
  return m * sgn(s, k, scale);
}

/// Parameters by name (the simulator's composed parameters, export of its parameter manager): 'name value' lines,
/// arrays as name.n / name.<i>, string parameters as '# name = value' lines.
class ParamMap
{
public:
  static ParamMap load(const std::string & path);
  double get(const std::string & name) const
  {
    const auto it = v_.find(name);
    if (it == v_.end()) throw std::invalid_argument("flagship_ad: missing parameter " + name);
    return it->second;
  }
  double get(const std::string & name, double fallback) const
  {
    const auto it = v_.find(name);
    return it == v_.end() ? fallback : it->second;
  }
  bool has(const std::string & name) const { return v_.count(name) > 0; }
  const std::string & str(const std::string & name) const
  {
    const auto it = s_.find(name);
    if (it == s_.end()) throw std::invalid_argument("flagship_ad: missing string parameter " + name);
    return it->second;
  }
  std::vector<double> vec(const std::string & name) const
  {
    const int n = static_cast<int>(get(name + ".n"));
    std::vector<double> out(n);
    for (int i = 0; i < n; ++i) out[i] = get(name + "." + std::to_string(i));
    return out;
  }
  std::map<std::string, double> & values() { return v_; }

private:
  std::map<std::string, double> v_;
  std::map<std::string, std::string> s_;
};

inline ParamMap ParamMap::load(const std::string & path)
{
  std::ifstream in(path);
  if (!in) throw std::invalid_argument("flagship_ad: cannot read " + path);
  ParamMap m;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    if (line[0] == '#') {
      // '# name = value': a string parameter
      const auto eq = line.find(" = ");
      std::istringstream ls(line.substr(1, eq == std::string::npos ? 0 : eq - 1));
      std::string k;
      if (eq != std::string::npos && (ls >> k)) m.s_[k] = line.substr(eq + 3);
      continue;
    }
    std::istringstream ls(line);
    std::string k;
    double x;
    if (ls >> k >> x) m.v_[k] = x;
  }
  return m;
}
}  // namespace tam::ocd::flagship_ad
