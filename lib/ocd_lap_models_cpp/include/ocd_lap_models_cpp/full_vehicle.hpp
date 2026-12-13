// Copyright 2026 TUM Autonomous Motorsport
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "ocd_lap_models_cpp/lap_vehicle.hpp"

namespace tam::ocd::lap_models
{
/// Smooth replacements of max / min / clamp / abs / step (width eps), any scalar type.
template <class T>
T spos(const T & x, double eps)
{
  using std::sqrt;
  return 0.5 * (x + sqrt(x * x + eps * eps));
}
template <class T>
T smax(const T & a, const T & b, double eps)
{
  return b + spos(T(a - b), eps);
}
template <class T>
T smin(const T & a, const T & b, double eps)
{
  return a - spos(T(a - b), eps);
}
template <class T>
T sclamp(const T & x, double lo, double hi, double eps)
{
  return smin(smax(x, T(lo), eps), T(hi), eps);
}
template <class T>
T sabs(const T & x, double eps)
{
  using std::sqrt;
  return sqrt(x * x + eps * eps);
}
template <class T>
T sstep(const T & x, double width)
{
  using std::tanh;
  return 0.5 * (1.0 + tanh(x / width));
}

/// Function of M scalars evaluated on a local Dual2<M> pass and chained into any scalar type (exact first and
/// second derivatives at the cost of the local pass; doubles are passed straight through).
template <int M, class F>
double chain_local(F f, const std::array<double, M> & in)
{
  return f(in);
}
template <int M, int N, class F>
Dual2<N> chain_local(F f, const std::array<Dual2<N>, M> & in)
{
  using L = Dual2<M>;
  std::array<L, M> z;
  for (int m = 0; m < M; ++m) z[m] = L::variable(in[m].v, m);
  const L r = f(z);
  return point_mass::chain_n<N, M>(in.data(), r.v, r.g.data(), r.h.data());
}

/// Table on a rectangular grid (row-major values[i * ny + j] at (x[i], y[j])): bicubic Hermite patches through all
/// knots with centred-difference slopes (C1, no kinks of the bilinear lookup), arguments clamped smoothly to the
/// grid (the bilinear lookup's constant extrapolation).
struct SmoothGrid2D
{
  std::vector<double> x, y, v, fx, fy, fxy;

  SmoothGrid2D() = default;
  SmoothGrid2D(std::vector<double> xs, std::vector<double> ys, std::vector<double> vals)
  : x(std::move(xs)), y(std::move(ys)), v(std::move(vals))
  {
    const int nx = static_cast<int>(x.size()), ny = static_cast<int>(y.size());
    if (nx < 2 || ny < 2 || static_cast<int>(v.size()) != nx * ny) throw std::invalid_argument("SmoothGrid2D size");
    auto slope = [](const std::vector<double> & k, int i, double fm, double f0, double fp, bool lo, bool hi) {
      if (lo) return (fp - f0) / (k[i + 1] - k[i]);
      if (hi) return (f0 - fm) / (k[i] - k[i - 1]);
      return (fp - fm) / (k[i + 1] - k[i - 1]);
    };
    fx.assign(v.size(), 0.0), fy.assign(v.size(), 0.0), fxy.assign(v.size(), 0.0);
    auto at = [&](int i, int j) { return v[i * ny + j]; };
    for (int i = 0; i < nx; ++i)
      for (int j = 0; j < ny; ++j) {
        fx[i * ny + j] = slope(x, i, i > 0 ? at(i - 1, j) : 0.0, at(i, j), i < nx - 1 ? at(i + 1, j) : 0.0, i == 0,
                               i == nx - 1);
        fy[i * ny + j] = slope(y, j, j > 0 ? at(i, j - 1) : 0.0, at(i, j), j < ny - 1 ? at(i, j + 1) : 0.0, j == 0,
                               j == ny - 1);
      }
    for (int i = 0; i < nx; ++i)
      for (int j = 0; j < ny; ++j) {
        auto fyat = [&](int ii) { return fy[ii * ny + j]; };
        fxy[i * ny + j] = slope(x, i, i > 0 ? fyat(i - 1) : 0.0, fyat(i), i < nx - 1 ? fyat(i + 1) : 0.0, i == 0,
                                i == nx - 1);
      }
  }

  template <class T>
  T operator()(const T & xq, const T & yq) const
  {
    const T xa = sclamp(xq, x.front(), x.back(), 1e-3 * (x.back() - x.front()));
    const T ya = sclamp(yq, y.front(), y.back(), 1e-3 * (y.back() - y.front()));
    const int nx = static_cast<int>(x.size()), ny = static_cast<int>(y.size());
    const double xv = value(xa), yv = value(ya);
    int i = static_cast<int>(std::upper_bound(x.begin(), x.end(), xv) - x.begin()) - 1;
    int j = static_cast<int>(std::upper_bound(y.begin(), y.end(), yv) - y.begin()) - 1;
    i = std::clamp(i, 0, nx - 2), j = std::clamp(j, 0, ny - 2);
    const double hx = x[i + 1] - x[i], hy = y[j + 1] - y[j];
    const T u = (xa - x[i]) / hx, w = (ya - y[j]) / hy;
    // Hermite basis
    auto h00 = [](const T & t) { return (2.0 * t - 3.0) * t * t + 1.0; };
    auto h10 = [](const T & t) { return ((t - 2.0) * t + 1.0) * t; };
    auto h01 = [](const T & t) { return (3.0 - 2.0 * t) * t * t; };
    auto h11 = [](const T & t) { return (t - 1.0) * t * t; };
    const T bu[4] = {h00(u), h01(u), h10(u) * hx, h11(u) * hx};
    const T bw[4] = {h00(w), h01(w), h10(w) * hy, h11(w) * hy};
    auto k = [&](int a, int b) { return (i + a) * ny + (j + b); };
    // value, x-slope, y-slope, cross derivative at the four corners
    const double F[4][4] = {
      {v[k(0, 0)], v[k(0, 1)], fy[k(0, 0)], fy[k(0, 1)]},
      {v[k(1, 0)], v[k(1, 1)], fy[k(1, 0)], fy[k(1, 1)]},
      {fx[k(0, 0)], fx[k(0, 1)], fxy[k(0, 0)], fxy[k(0, 1)]},
      {fx[k(1, 0)], fx[k(1, 1)], fxy[k(1, 0)], fxy[k(1, 1)]}};
    T r(0.0);
    for (int a = 0; a < 4; ++a) {
      T row(0.0);
      for (int b = 0; b < 4; ++b) row += F[a][b] * bw[b];
      r += bu[a] * row;
    }
    return r;
  }
};

/// 1D table: Hermite cubic through all knots (centred slopes), argument clamped smoothly to the knot range.
struct SmoothGrid1D
{
  std::vector<double> x, v, d;

  SmoothGrid1D() = default;
  SmoothGrid1D(std::vector<double> xs, std::vector<double> vals) : x(std::move(xs)), v(std::move(vals))
  {
    const int n = static_cast<int>(x.size());
    if (n < 2 || static_cast<int>(v.size()) != n) throw std::invalid_argument("SmoothGrid1D size");
    d.assign(n, 0.0);
    for (int i = 0; i < n; ++i)
      d[i] = i == 0 ? (v[1] - v[0]) / (x[1] - x[0])
                    : i == n - 1 ? (v[n - 1] - v[n - 2]) / (x[n - 1] - x[n - 2])
                                 : (v[i + 1] - v[i - 1]) / (x[i + 1] - x[i - 1]);
  }
  template <class T>
  T operator()(const T & xq) const
  {
    const T xa = sclamp(xq, x.front(), x.back(), 1e-3 * (x.back() - x.front()));
    const int n = static_cast<int>(x.size());
    int i = static_cast<int>(std::upper_bound(x.begin(), x.end(), value(xa)) - x.begin()) - 1;
    i = std::clamp(i, 0, n - 2);
    const double h = x[i + 1] - x[i];
    const T t = (xa - x[i]) / h;
    return ((2.0 * t - 3.0) * t * t + 1.0) * v[i] + ((t - 2.0) * t + 1.0) * t * h * d[i] +
           (3.0 - 2.0 * t) * t * t * v[i + 1] + (t - 1.0) * t * t * h * d[i + 1];
  }
};

/// Identified engine (the simulator's engine model) and its turbo, smoothed:
/// the bilinear maps as C1 Hermite surfaces, the part / full-throttle blend and the rev limit as smooth
/// steps; the overrun fuel cut, the shift cut and the boost residual network are left out.
struct EngineParams
{
  SmoothGrid2D part_Nm, part_boost_Nm_per_kPa;  // (rpm, throttle %)
  SmoothGrid2D wot_Nm;                           // (rpm, boost kPa)
  SmoothGrid1D fuel_cut_Nm;                      // (rpm)
  double blend_start_pct{kUnset}, blend_end_pct{kUnset}, rev_limit_rpm{kUnset};
  SmoothGrid2D capacity_kPa, aim_kPa;  // (throttle %, rpm)
  double aim_offset_kPa{kUnset}, aim_min_rpm{kUnset};
  double tau_rise{kUnset}, rise_rpm_slope{kUnset}, spool_feedback{kUnset};
  double tau_second{kUnset}, tau_fall{kUnset}, tau_pressure{kUnset};
  double plenum_gain_kPa{kUnset}, plenum_throttle_scale_pct{kUnset}, tau_deficit{kUnset};
  double capacity_rpm_exponent{kUnset};
  double rpm_reference{kUnset}, pressure_min_kPa{kUnset};  // spool / air demand normalisation, boost floor
  // the capacity grows above capacity_extrapolation_rpm, phased in over the throttle range
  double capacity_extrapolation_rpm{kUnset}, capacity_throttle_start_pct{kUnset}, capacity_throttle_end_pct{kUnset};

  /// Crank torque [Nm] at engine speed [rpm], throttle [%] (actual) and boost [kPa].
  template <class T>
  T torque(const T & rpm, const T & thr, const T & boost) const
  {
    const T part = part_Nm(rpm, thr) + part_boost_Nm_per_kPa(rpm, thr) * boost;
    const T wot = wot_Nm(rpm, smax(boost, T(0.0), 1.0));
    const T w = sclamp(T((thr - blend_start_pct) / (blend_end_pct - blend_start_pct)), 0.0, 1.0, 0.02);
    const T on = (1.0 - w) * part + w * wot;
    const T lim = sstep(T(rpm - rev_limit_rpm), 40.0);
    return (1.0 - lim) * on + lim * fuel_cut_Nm(rpm);
  }
  /// Boost the turbo heads for [kPa]: the wastegate's aim, limited by the turbo's capacity (steady state).
  template <class T>
  T boost_target(const T & thr, const T & rpm) const
  {
    const T cap_tab = capacity_kPa(thr, rpm);
    const double span = capacity_throttle_end_pct - capacity_throttle_start_pct;
    const T share = sclamp(T((thr - capacity_throttle_start_pct) / span), 0.0, 1.0, 0.02);
    const T cap = cap_tab + share * (cap_tab + 100.0) * spos(T(rpm / capacity_extrapolation_rpm - 1.0), 0.01);
    const T aim = aim_kPa(thr, smax(rpm, T(aim_min_rpm), 50.0)) + aim_offset_kPa;
    return smin(aim, cap, 2.0);
  }
};

/// Parameters of the full vehicle on top of the lap-time vehicle's (loads, camber, steering, tires, aero, mass).
struct FullVehicleParams
{
  LapVehicleParams base;
  EngineParams engine;
  std::vector<double> gears;
  double final_drive{kUnset}, efficiency{kUnset}, I_engine{kUnset};
  double I_wheel_f{kUnset}, I_wheel_r{kUnset};
  double r_f{kUnset}, r_r{kUnset};
  SmoothTable1D r_scale;  // dynamic rolling radius scale over vx
  bool has_r_scale{false};
  double lsd_preload{kUnset}, lsd_lock_drive{kUnset}, lsd_lock_coast{kUnset};
  // LSD model (vehicle file key lsd.model): 0 = legacy (per-wheel capacity max(preload, lock |T|), tanh of the
  // differential speed), 1 = stick-slip ramp differential in the setup-sheet convention (the left-right torque
  // difference limited to max(preload, lock |T_ramp|), lock = drive / coast by the sign of the ramp torque, static /
  // kinetic friction ratio over the stick band, the ramp torque that sets the capacity lagged by the clutch-pack
  // build-up / release time constants; Lsd::kStickSlip). Ramp torque: transmission or carrier (without the engine
  // inertia reaction of the lumped rear axle).
  int lsd_model{0};
  double lsd_static_ratio{kUnset}, lsd_stick_band{kUnset};
  double lsd_capacity_tau{kUnset}, lsd_capacity_release_tau{kUnset};
  bool lsd_input_carrier{false};
  double brake_Nm_per_bar{kUnset};  // per wheel: bore area x pad lever x friction (hot)
  double p_max_bar{kUnset};
  double throttle_min{kUnset}, throttle_max{kUnset};  // the actual throttle range (actuator floor, command 1)
  // slip penalty: (|kappa| - slip_frac kappa_peak)_+^2 and the same for alpha, weight w_slip (time integral)
  double w_slip{0.0}, slip_frac{0.95};
  double w_p_rate{1e-4}, w_throttle_rate{1e-4};  // (100 bar/s)^2, (1/s)^2
  // pressure rate bounds [bar/s] (a brake actuator's rise and fall rates; the structural default leaves them free)
  double p_rate_rise_bar_s{1e4}, p_rate_fall_bar_s{1e4};
  double shift_width_m{1.5};  // gear ratio blends over this distance at a shift
  double cut_drag_scale{1.0};  // shift cuts (set_cuts): the ECU cut's drag torque = scale x the fuel-cut torque
  bool rpm_row{false};         // engine-speed row (rev limit - rpm_margin - rpm >= 0); off: the row is constant
  double rpm_margin{0.0};

  static FullVehicleParams from_map(const std::map<std::string, double> & v);
};

/// Full vehicle in the curvilinear frame (s the independent variable) with the simulator's actual inputs:
///
///   x = (vx, vy, r, n, xi, delta, vw_FL, vw_FR, vw_ax, vw_df, s1, sp, core, def, thr, p_1..nb[, lsd_T])
///       body velocities, yaw rate, lateral offset, heading to the centre line, steering angle; wheel speeds as
///       circumferential speeds omega r (front wheels, rear axle mean, rear differential half difference); turbo
///       spool states s1 -> sp -> core and plenum deficit [bar]; actual throttle; brake pressure(s) [100 bar] (one
///       with the static bias or one per wheel); Lsd::kStickSlip: the lagged LSD ramp torque [kNm]
///   u = (steer_rate, throttle_rate, p_rate_1..nb, ax_lt, ay_lt)
///       rates of the steering, throttle and pressures (free, priced in the objective); the specific forces of the
///       quasi-static load transfer (algebraic, rows tie them to the forces)
///   path (= 0): ax_lt, ay_lt - the specific forces; (>= 0): Fz - Fz_min per wheel, the engine-speed margin (set_rpm_row)
///
/// Wheels: tire slips from the wheel speeds; beyond the load-dependent peak the slip and slip angle passed to the
/// MF6.2 saturate smoothly (the force stays at the peak, the combined coupling remains) and a penalty prices the
/// excess. Engine torque from the identified maps at the rear axle through the gear of a schedule over s (ratio
/// blended over shift_width_m), turbo spool / pressure lags and the plenum deficit as states, LSD (preload, drive /
/// coast locking) between the rear wheels, brake torque per wheel from the pressures (hot friction).
/// LSD of FullVehicle: the legacy friction law or the stick-slip ramp differential with the capacity lag (one more
/// state: the lagged ramp torque [kNm], last state).
enum class Lsd { kLegacy, kStickSlip };

template <Braking B = Braking::kStaticBias, Lsd D = Lsd::kLegacy>
class FullVehicle
{
public:
  static constexpr bool kPerWheel = B == Braking::kPerWheel;
  static constexpr bool kStickSlip = D == Lsd::kStickSlip;
  static constexpr int nb = kPerWheel ? 4 : 1;
  static constexpr int kVx = 0, kVy = 1, kR = 2, kN = 3, kXi = 4, kDelta = 5, kVwFL = 6, kVwFR = 7, kVwAx = 8,
                       kVwDf = 9, kS1 = 10, kSp = 11, kCore = 12, kDef = 13, kThr = 14, kP = 15;
  static constexpr int kLsd = 15 + nb;  // kStickSlip: lagged ramp torque [kNm]
  static constexpr int nx = 15 + nb + (kStickSlip ? 1 : 0);
  static constexpr int kSteerRate = 0, kThrRate = 1, kPRate = 2, kAxLt = 2 + nb, kAyLt = 3 + nb;
  static constexpr int nu = 4 + nb;
  static constexpr int nz = nx + nu;
  static constexpr int kRowAx = 0, kRowAy = 1, kRowLoad = 2, kRowRpm = 6;
  static constexpr int npath = 7;
  using Wheels = lap_models::Wheels;

  explicit FullVehicle(FullVehicleParams p) : p_(std::move(p)) { build_peaks(); }
  const FullVehicleParams & params() const { return p_; }

  /// Gear schedule over s: gear g[i] from s_from[i] on (periodic over lap; the first entry holds before the first
  /// shift as well). Ratio steps are blended over shift_width_m.
  void set_gears(std::vector<double> s_from, std::vector<int> gear, double lap)
  {
    if (s_from.empty() || s_from.size() != gear.size()) throw std::invalid_argument("set_gears");
    gs_ = std::move(s_from), gg_ = std::move(gear), lap_ = lap;
  }

  static void path_bounds(double * lb, double * ub)
  {
    for (int i = 0; i < npath; ++i) lb[i] = ub[i] = 0.0;
    for (int i = 0; i < 4; ++i) ub[kRowLoad + i] = 1e20;
    ub[kRowRpm] = 1e20;
  }

  /// Prescribed shift cuts over s (e.g. the flagship's shift windows at the plan's speed), linear between the
  /// samples (ascending s in [0, lap)): ratio_cut zeroes the engine torque, ecu_cut blends it to the drag torque,
  /// boost_cut lowers the turbo's spool target by that fraction. Empty: no cuts.
  void set_cuts(std::vector<double> s, std::vector<double> ratio_cut, std::vector<double> ecu_cut,
                std::vector<double> boost_cut)
  {
    if (s.size() != ratio_cut.size() || s.size() != ecu_cut.size() || s.size() != boost_cut.size())
      throw std::invalid_argument("set_cuts");
    cs_ = std::move(s), crc_ = std::move(ratio_cut), cec_ = std::move(ecu_cut), cbc_ = std::move(boost_cut);
  }
  /// The cuts at s (zero without set_cuts).
  void cuts(double s, double & rc, double & ec, double & bc) const
  {
    rc = ec = bc = 0.0;
    if (cs_.size() < 2) return;
    const double sm = lap_ > 0.0 ? s - lap_ * std::floor(s / lap_) : s;
    if (sm <= cs_.front() || sm >= cs_.back()) return;
    const std::size_t i = static_cast<std::size_t>(std::upper_bound(cs_.begin(), cs_.end(), sm) - cs_.begin());
    const double w = (sm - cs_[i - 1]) / (cs_[i] - cs_[i - 1]);
    rc = crc_[i - 1] + w * (crc_[i] - crc_[i - 1]);
    ec = cec_[i - 1] + w * (cec_[i] - cec_[i - 1]);
    bc = cbc_[i - 1] + w * (cbc_[i] - cbc_[i - 1]);
  }

  /// Continuation of the slip penalty (weight, threshold as a fraction of the peak).
  void set_slip(double w_slip, double slip_frac) { p_.w_slip = w_slip, p_.slip_frac = slip_frac; }
  /// The engine-speed row on / off (rev limit - margin).
  void set_rpm_row(bool on, double margin) { p_.rpm_row = on, p_.rpm_margin = margin; }
  const std::vector<double> & gear_s() const { return gs_; }
  const std::vector<int> & gear_g() const { return gg_; }

  static std::vector<std::string> channels()
  {
    std::vector<std::string> c = {"vx",    "vy",    "r",     "n",  "xi",  "delta", "vw_FL", "vw_FR",
                                  "vw_ax", "vw_df", "boost_s1", "boost_sp", "boost_core", "boost_def", "thr"};
    const char * wheels[4] = {"FL", "FR", "RL", "RR"};
    if constexpr (kPerWheel)
      for (auto w : wheels) c.push_back(std::string("p_") + w);
    else
      c.push_back("p");
    if constexpr (kStickSlip) c.push_back("lsd_T");
    c.push_back("steer_rate"), c.push_back("thr_rate");
    if constexpr (kPerWheel)
      for (auto w : wheels) c.push_back(std::string("p_rate_") + w);
    else
      c.push_back("p_rate");
    c.push_back("ax_lt"), c.push_back("ay_lt");
    return c;
  }

  void variable_bounds(double n_lo, double n_hi, double * lb, double * ub) const
  {
    const auto & q = p_.base;
    auto set = [&](int i, double lo, double hi) { lb[i] = lo, ub[i] = hi; };
    set(kVx, 3.0, 95.0), set(kVy, -15.0, 15.0), set(kR, -3.0, 3.0), set(kN, n_lo, n_hi), set(kXi, -1.2, 1.2);
    set(kDelta, -q.delta_max, q.delta_max);
    for (int i = kVwFL; i <= kVwAx; ++i) set(i, 0.0, 110.0);
    set(kVwDf, -20.0, 20.0);
    set(kS1, -0.6, 3.0), set(kSp, -0.6, 3.0), set(kCore, -0.6, 3.0), set(kDef, -2.0, 2.0);
    set(kThr, p_.throttle_min, p_.throttle_max);
    for (int i = 0; i < nb; ++i) set(kP + i, 0.0, p_.p_max_bar / 100.0);
    if constexpr (kStickSlip) set(kLsd, -20.0, 20.0);
    set(nx + kSteerRate, -q.delta_rate_max, q.delta_rate_max), set(nx + kThrRate, -50.0, 50.0);
    for (int i = 0; i < nb; ++i) set(nx + kPRate + i, -p_.p_rate_fall_bar_s / 100.0, p_.p_rate_rise_bar_s / 100.0);
    set(nx + kAxLt, -60.0, 60.0), set(nx + kAyLt, -70.0, 70.0);
  }

  static double s_dot(const double * x, const TrackPoint & t)
  {
    return (x[kVx] * std::cos(x[kXi]) - x[kVy] * std::sin(x[kXi])) / (1.0 - x[kN] * t.Omega_z);
  }

  /// Total ratio (gear x final drive) at s and its derivative along s: the gear of the last entry before the first
  /// shift, each shift a smooth step over shift_width_m (shifts are kept away from the start line by the schedule).
  void ratio(double s, double & i_tot, double & di_ds) const
  {
    if (gs_.empty()) {
      i_tot = p_.gears[3] * p_.final_drive, di_ds = 0.0;
      return;
    }
    const double w = p_.shift_width_m;
    const double sm = lap_ > 0.0 ? s - lap_ * std::floor(s / lap_) : s;
    double g = p_.gears[gg_.back() - 1], dg = 0.0;
    for (std::size_t k = 0; k < gs_.size(); ++k) {
      const double prev = p_.gears[(k == 0 ? gg_.back() : gg_[k - 1]) - 1], next = p_.gears[gg_[k] - 1];
      const double th = std::tanh((sm - gs_[k]) / w);
      g += (next - prev) * 0.5 * (1.0 + th);
      dg += (next - prev) * 0.5 * (1.0 - th * th) / w;
    }
    i_tot = g * p_.final_drive, di_ds = dg * p_.final_drive;
  }

  template <class T>
  void eval(const T * x, const T * u, const TrackPoint & t, T * dx, T & q, T * path, Wheels * wheels = nullptr) const
  {
    using std::atan;
    using std::cos;
    using std::sin;
    using std::tanh;
    const auto & P = p_;
    const auto & q0 = P.base;
    const T & vx = x[kVx];
    const T & vy = x[kVy];
    const T & r = x[kR];
    const T & n = x[kN];
    const T & xi = x[kXi];
    const T & delta = x[kDelta];
    const T & ax_lt = u[kAxLt];
    const T & ay_lt = u[kAyLt];
    const double b = q0.L - q0.a;

    const T cos_xi = cos(xi), sin_xi = sin(xi);
    const T s_dot = (vx * cos_xi - vy * sin_xi) / (1.0 - n * t.Omega_z);
    const T inv_s_dot = 1.0 / s_dot;
    const double sm = std::sin(t.mu), cm = std::cos(t.mu), sp = std::sin(t.phi);
    const T gx = kGravity * (sm * cos_xi - cm * sp * sin_xi);
    const T gy = -kGravity * (sm * sin_xi + cm * sp * cos_xi);
    // normal acceleration: gravity's normal part minus the centripetal acceleration over the ribbon's vertical
    // curvature (as in lap_vehicle.hpp)
    const T V_omega = (t.Omega_y * (vx * cos_xi - vy * sin_xi) - t.Omega_x * (vx * sin_xi + vy * cos_xi)) * s_dot;
    const T g_n = kGravity * cm * std::cos(t.phi) - V_omega;

    // --- quasi-static loads, camber, road-wheel angles (the lap-time vehicle's fits)
    const T vx2 = vx * vx;
    const T F_drag = 0.5 * q0.rho * q0.CDA * vx2;
    const T ax_g = ax_lt * (q0.m / kGravity);
    T aero_axle[2] = {T(0.0), T(0.0)};
    if (q0.aero_law) aero_law_axles(q0, vx, ax_lt, ay_lt, aero_axle[0], aero_axle[1]);
    T Fz[4];
    for (int i = 0; i < 4; ++i) {
      const int a_i = i / 2;
      const double s_i = i % 2 == 0 ? 1.0 : -1.0, d_i = (i == 0 || i == 3) ? 1.0 : -1.0;
      const T aero = q0.a0[a_i] + q0.a1[a_i] * ax_lt + q0.a2[a_i] * vx2 / 1000.0 + q0.a3[a_i] * ay_lt * ay_lt / 100.0;
      Fz[i] = q0.c_static[i] * (g_n / kGravity) + 0.5 * vx2 * (aero + s_i * q0.y_asym[a_i]) +
              (a_i == 0 ? -0.5 : 0.5) * q0.m * ax_lt * q0.kx -
              s_i * q0.m * ay_lt *
                (q0.k_lat[a_i] + q0.k_lat_v[a_i] * vx2 / 1000.0 + q0.k_lat_2[a_i] * ay_lt * ay_lt / 100.0) +
              d_i * (q0.w1 * delta + q0.w3 * delta * delta * delta) + q0.q_ay2[a_i] * ay_lt * ay_lt -
              s_i * q0.x_axay[a_i] * ax_g * ay_lt + 0.5 * aero_axle[a_i];
      path[kRowLoad + i] = (Fz[i] - q0.Fz_min) / 1000.0;
    }
    const double xw[4] = {q0.a, q0.a, -b, -b};
    const double yw[4] = {0.5 * q0.T_f, -0.5 * q0.T_f, 0.5 * q0.T_r, -0.5 * q0.T_r};
    const T d2 = delta * delta, d3 = d2 * delta, ay2 = ay_lt * ay_lt;
    const T feat[LapVehicleParams::kCamberTerms] = {T(1.0), ay_lt, ay2, ay2 * ay_lt, ax_lt, vx2, ay_lt * vx2, delta, d2};

    // --- wheel speeds: circumferential (omega r_static) -> slips with the dynamic radius
    const T rs = P.has_r_scale ? lookup(P.r_scale, vx) : T(1.0);
    const T vw[4] = {x[kVwFL], x[kVwFR], x[kVwAx] + x[kVwDf], x[kVwAx] - x[kVwDf]};
    T Fx_sum(0.0), Fy_sum(0.0), Mz(0.0), fx_t[4], excess(0.0);
    for (int i = 0; i < 4; ++i) {
      const auto & c = q0.steer[i];
      const T dw = c[0] + c[1] * delta + c[2] * d2 + c[3] * d3;
      const T cd = cos(dw), sd = sin(dw);
      const T vwx = vx - r * yw[i], vwy = vy + r * xw[i];
      const T vtx = cd * vwx + sd * vwy, vty = -sd * vwx + cd * vwy;
      const T alpha = -atan(vty / vtx);
      const T kappa = (vw[i] * rs - vtx) / vtx;
      T gamma(0.0);
      for (int f = 0; f < LapVehicleParams::kCamberTerms; ++f)
        if (q0.camber[i][f] != 0.0) gamma += q0.camber[i][f] * feat[f];
      const bool right = i % 2 == 1;
      const int ax = i / 2;
      const T a_arg = right ? T(-alpha) : alpha;
      // load-dependent peaks of this axle (left-wheel convention of the MF), smooth saturation beyond them
      const T kp = lookup(kpk_pos_[ax], Fz[i]), km = lookup(kpk_neg_[ax], Fz[i]);
      const T ap = lookup(apk_pos_[ax], Fz[i]), am = lookup(apk_neg_[ax], Fz[i]);
      const T k_pk = km + (kp - km) * sstep(kappa, 0.002);
      const T a_pk = am + (ap - am) * sstep(a_arg, 0.002);
      const T k_sat = saturate(kappa, k_pk), a_sat = saturate(a_arg, a_pk);
      T fx, fy;
      mf62_eval(i < 2 ? q0.tire_f : q0.tire_r, Fz[i], a_sat, k_sat, gamma, i < 2 ? q0.dp_f : q0.dp_r, fx, fy);
      if (right) fy = -fy;
      fx_t[i] = fx;
      const T Fxb = cd * fx - sd * fy, Fyb = sd * fx + cd * fy;
      Fx_sum += Fxb;  // rolling resistance acts in the wheel's torque balance (T_load), the tire force carries it
      Fy_sum += Fyb;
      Mz += xw[i] * Fyb - yw[i] * Fxb;
      const T ek = spos(T(sabs(kappa, 1e-4) - P.slip_frac * k_pk), 1e-3);
      const T ea = spos(T(sabs(a_arg, 1e-4) - P.slip_frac * a_pk), 1e-3);
      excess += ek * ek + ea * ea;
      if (wheels) {
        wheels->Fz[i] = value(Fz[i]), wheels->alpha[i] = value(alpha), wheels->kappa[i] = value(kappa);
        wheels->gamma[i] = value(gamma), wheels->Fx[i] = value(fx), wheels->Fy[i] = value(fy);
      }
    }
    Fx_sum = Fx_sum - F_drag;
    path[kRowAx] = ax_lt - Fx_sum / q0.m;
    path[kRowAy] = ay_lt - Fy_sum / q0.m;

    // --- drivetrain: gear ratio at s, engine speed, turbo, engine torque, LSD
    double i_tot, di_ds;
    ratio(t.s, i_tot, di_ds);
    const double r_stat[4] = {P.r_f, P.r_f, P.r_r, P.r_r};
    const T omega_ax = x[kVwAx] / P.r_r;
    const T rpm = omega_ax * i_tot * (30.0 / M_PI);
    path[kRowRpm] = P.rpm_row ? T((P.engine.rev_limit_rpm - P.rpm_margin - rpm) / 1000.0) : T(1.0);
    const T thr_pct = 100.0 * x[kThr];
    const T boost = 100.0 * (x[kCore] + x[kDef]);  // kPa
    T T_eng = chain_local<3>(
      [&](const auto & z) { return P.engine.torque(z[0], z[1], z[2]); }, std::array<T, 3>{rpm, thr_pct, boost});
    T target = chain_local<2>(
      [&](const auto & z) { return P.engine.boost_target(z[0], z[1]); }, std::array<T, 2>{thr_pct, rpm});
    double cut_r, cut_e, cut_b;
    cuts(t.s, cut_r, cut_e, cut_b);
    if (cut_r > 0.0 || cut_e > 0.0) {
      const T drag = P.cut_drag_scale * P.engine.fuel_cut_Nm(rpm);
      T_eng = ((1.0 - cut_e) * T_eng + cut_e * drag) * (1.0 - cut_r);
    }
    target = target * (1.0 - cut_b);
    const T T_trans = T_eng * i_tot * P.efficiency;
    T p_w[4];
    if constexpr (kPerWheel) {
      for (int i = 0; i < 4; ++i) p_w[i] = 100.0 * x[kP + i];
    } else {
      const double rear = (1.0 - q0.brake_front) / q0.brake_front;
      p_w[0] = p_w[1] = 100.0 * x[kP], p_w[2] = p_w[3] = 100.0 * rear * x[kP];
    }
    T T_load[4], T_brake[4];
    for (int i = 0; i < 4; ++i) {
      T_load[i] = r_stat[i] * rs * (fx_t[i] + q0.c_rr * Fz[i]);
      T_brake[i] = P.brake_Nm_per_bar * p_w[i] * tanh(vw[i] / 0.5);
    }
    const double I_rear = 2.0 * P.I_wheel_r + i_tot * i_tot * P.I_engine;
    T M_lsd, T_ramp;
    if constexpr (kStickSlip) {
      // ramp torque; carrier: without the engine inertia reaction (the engine is lumped onto the rear axle)
      T_ramp = T_trans;
      if (P.lsd_input_carrier) {
        const T w_dot = (T_trans - T_load[2] - T_load[3] - T_brake[2] - T_brake[3]) / I_rear;
        T_ramp = T_trans - i_tot * i_tot * P.I_engine * w_dot;
      }
      const T T_cap = 1000.0 * x[kLsd];  // lagged ramp torque (capacity)
      const T lock = P.lsd_lock_coast + (P.lsd_lock_drive - P.lsd_lock_coast) * sstep(T_cap, 20.0);
      const T cap = 0.5 * smax(T(lock * sabs(T_cap, 1.0)), T(P.lsd_preload), 10.0);  // per wheel
      const T w_df = x[kVwDf] / P.r_r;                                               // differential speed
      const T sliding = sclamp(T((sabs(w_df, 1e-3) - P.lsd_stick_band) / P.lsd_stick_band), 0.0, 1.0, 0.02);
      const T limit = cap * (P.lsd_static_ratio + (1.0 - P.lsd_static_ratio) * sliding);
      M_lsd = tanh(w_df) * limit;
    } else {
      const T lock = P.lsd_lock_coast + (P.lsd_lock_drive - P.lsd_lock_coast) * sstep(T_trans, 20.0);
      const T cap = smax(T(lock * sabs(T_trans, 1.0)), T(P.lsd_preload), 10.0);
      M_lsd = tanh(x[kVwDf] / P.r_r) * cap;
      T_ramp = T_trans;
    }
    (void)T_ramp;

    T xd[nx];
    xd[kVx] = Fx_sum / q0.m + gx + vy * r;
    xd[kVy] = Fy_sum / q0.m + gy - vx * r;
    xd[kR] = Mz / q0.Iz;
    xd[kN] = vx * sin_xi + vy * cos_xi;
    xd[kXi] = r - t.Omega_z * s_dot;
    xd[kDelta] = u[kSteerRate];
    xd[kVwFL] = P.r_f * (-T_brake[0] - T_load[0]) / P.I_wheel_f;
    xd[kVwFR] = P.r_f * (-T_brake[1] - T_load[1]) / P.I_wheel_f;
    const T omega_ax_dot = (T_trans - T_load[2] - T_load[3] - T_brake[2] - T_brake[3]) / I_rear;
    xd[kVwAx] = P.r_r * omega_ax_dot;
    xd[kVwDf] = P.r_r * (-2.0 * M_lsd - T_load[2] - T_brake[2] + T_load[3] + T_brake[3]) / (2.0 * P.I_wheel_r);
    // turbo: spool (rise / fall time constants blended), second stage, pressure; plenum deficit from the change
    // of the air demand (1 - exp(-thr / scale)) rpm / rpm_reference
    const auto & E = P.engine;
    const T s1 = 100.0 * x[kS1];
    const T tau_r = E.tau_rise * exp(T(E.rise_rpm_slope * (rpm - E.rpm_reference) / 1000.0)) /
                    (1.0 + E.spool_feedback * spos(s1, 1.0) / 100.0);
    const T rising = sstep(T(target - s1), 2.0);
    const T tau_s1 = E.tau_fall + (tau_r - E.tau_fall) * rising;
    xd[kS1] = (target / 100.0 - x[kS1]) / tau_s1;
    xd[kSp] = (x[kS1] - x[kSp]) / E.tau_second;
    xd[kCore] = (x[kSp] - x[kCore]) / E.tau_pressure;
    const T e_thr = exp(-thr_pct / E.plenum_throttle_scale_pct);
    const T rpm_dot = (30.0 / M_PI) * (i_tot * omega_ax_dot + di_ds * s_dot * omega_ax);
    const T demand_dot = (e_thr * 100.0 * u[kThrRate] / E.plenum_throttle_scale_pct) * rpm / E.rpm_reference +
                         (1.0 - e_thr) * rpm_dot / E.rpm_reference;
    xd[kDef] = -x[kDef] / E.tau_deficit - E.plenum_gain_kPa * demand_dot * (smax(boost, T(E.pressure_min_kPa), 1.0) + 100.0) / 1e4;
    xd[kThr] = u[kThrRate];
    for (int i = 0; i < nb; ++i) xd[kP + i] = u[kPRate + i];
    if constexpr (kStickSlip) {
      // capacity lag: build-up time constant, the release one while the ramp torque falls in magnitude or changes
      // sign (smooth switch)
      const T lag = x[kLsd], target = T_ramp / 1000.0;
      const T rel = smax(sstep(T(sabs(lag, 1e-3) - sabs(target, 1e-3)), 0.01), sstep(T(-lag * target), 1e-3), 0.01);
      const T tau = P.lsd_capacity_tau + (P.lsd_capacity_release_tau - P.lsd_capacity_tau) * sclamp(rel, 0.0, 1.0, 0.01);
      xd[kLsd] = (target - lag) / tau;
    }
    for (int i = 0; i < nx; ++i) dx[i] = xd[i] * inv_s_dot;

    T reg = q0.w_steer_rate * u[kSteerRate] * u[kSteerRate] + P.w_throttle_rate * u[kThrRate] * u[kThrRate] +
            P.w_slip * excess;
    for (int i = 0; i < nb; ++i) reg += P.w_p_rate * u[kPRate + i] * u[kPRate + i];
    q = inv_s_dot * (1.0 + reg);
  }

  /// Quantities for analysis at a node (doubles): engine speed, crank torque, boost, gear ratio.
  void drivetrain(const double * x, const TrackPoint & t, double & rpm, double & torque, double & boost,
                  double & i_tot) const
  {
    double di;
    ratio(t.s, i_tot, di);
    rpm = x[kVwAx] / p_.r_r * i_tot * 30.0 / M_PI;
    boost = 100.0 * (x[kCore] + x[kDef]);
    torque = p_.engine.torque(rpm, 100.0 * x[kThr], boost);
  }

private:
  /// x on [-pk, pk] almost unchanged, beyond it approaching pk smoothly (x / (1 + (x/pk)^8)^(1/8)).
  template <class T>
  static T saturate(const T & x, const T & pk)
  {
    using std::pow;
    const T a = x / pk;
    const T a2 = a * a, a4 = a2 * a2;
    return x / pow(T(1.0 + a4 * a4), 0.125);
  }

  /// Load-dependent peak slips (pure slip) of both axles' tires at their static camber, as smooth tables.
  void build_peaks()
  {
    const auto & q = p_.base;
    std::vector<double> fz;
    for (double f = 250.0; f <= 12000.0; f += 250.0) fz.push_back(f);
    for (int ax = 0; ax < 2; ++ax) {
      const auto & tire = ax == 0 ? q.tire_f : q.tire_r;
      const double dp = ax == 0 ? q.dp_f : q.dp_r;
      const double gamma = q.camber[ax == 0 ? 0 : 2][0];
      std::vector<double> kp, km, ap, am;
      for (double f : fz) {
        double best[4] = {0, 0, 0, 0}, arg[4] = {0.3, -0.3, 0.3, -0.3};
        for (int i = 1; i <= 600; ++i) {
          const double s = 0.0005 * i;
          double fx, fy;
          mf62_forces(tire, f, 0.0, s, gamma, dp, fx, fy);
          if (fx > best[0]) best[0] = fx, arg[0] = s;
          mf62_forces(tire, f, 0.0, -s, gamma, dp, fx, fy);
          if (-fx > best[1]) best[1] = -fx, arg[1] = -s;
          mf62_forces(tire, f, s, 0.0, gamma, dp, fx, fy);
          if (std::abs(fy) > best[2]) best[2] = std::abs(fy), arg[2] = s;
          mf62_forces(tire, f, -s, 0.0, gamma, dp, fx, fy);
          if (std::abs(fy) > best[3]) best[3] = std::abs(fy), arg[3] = -s;
        }
        kp.push_back(std::min(arg[0], 0.2)), km.push_back(std::min(-arg[1], 0.2));
        ap.push_back(std::min(arg[2], 0.25)), am.push_back(std::min(-arg[3], 0.25));
      }
      // light smoothing of the scanned peaks (0.0005 grid steps)
      auto smooth = [](std::vector<double> y) {
        std::vector<double> o = y;
        for (std::size_t i = 1; i + 1 < y.size(); ++i) o[i] = 0.25 * y[i - 1] + 0.5 * y[i] + 0.25 * y[i + 1];
        return o;
      };
      kpk_pos_[ax] = SmoothTable1D(fz, smooth(kp), 0.02);
      kpk_neg_[ax] = SmoothTable1D(fz, smooth(km), 0.02);
      apk_pos_[ax] = SmoothTable1D(fz, smooth(ap), 0.02);
      apk_neg_[ax] = SmoothTable1D(fz, smooth(am), 0.02);
    }
  }

  FullVehicleParams p_;
  std::array<SmoothTable1D, 2> kpk_pos_, kpk_neg_, apk_pos_, apk_neg_;
  std::vector<double> gs_;
  std::vector<int> gg_;
  double lap_{0.0};
  std::vector<double> cs_, crc_, cec_, cbc_;
};

inline FullVehicleParams FullVehicleParams::from_map(const std::map<std::string, double> & v)
{
  auto get = [&](const std::string & k) {
    const auto it = v.find(k);
    if (it == v.end()) throw std::invalid_argument("FullVehicleParams: missing " + k);
    return it->second;
  };
  auto opt = [&](const std::string & k, double fallback) {
    const auto it = v.find(k);
    return it == v.end() ? fallback : it->second;
  };
  auto vec = [&](const std::string & k) {
    const int n = static_cast<int>(get(k + ".n"));
    std::vector<double> out(n);
    for (int i = 0; i < n; ++i) out[i] = get(k + "." + std::to_string(i));
    return out;
  };
  FullVehicleParams p;
  p.base = LapVehicleParams::from_map(v);
  auto & e = p.engine;
  const auto rpm = vec("eng.rpm"), thr = vec("eng.thr"), bst = vec("eng.boost");
  e.part_Nm = SmoothGrid2D(rpm, thr, vec("eng.part"));
  e.part_boost_Nm_per_kPa = SmoothGrid2D(rpm, thr, vec("eng.part_boost"));
  e.wot_Nm = SmoothGrid2D(rpm, bst, vec("eng.wot"));
  e.fuel_cut_Nm = SmoothGrid1D(rpm, vec("eng.fuel_cut"));
  e.blend_start_pct = get("eng.blend_start"), e.blend_end_pct = get("eng.blend_end");
  e.rev_limit_rpm = get("eng.rev_limit");
  const auto bthr = vec("turbo.thr"), brpm = vec("turbo.rpm");
  e.capacity_kPa = SmoothGrid2D(bthr, brpm, vec("turbo.capacity"));
  e.aim_kPa = SmoothGrid2D(bthr, brpm, vec("turbo.aim"));
  e.aim_offset_kPa = get("turbo.aim_offset"), e.aim_min_rpm = get("turbo.aim_min_rpm");
  e.tau_rise = get("turbo.tau_rise"), e.rise_rpm_slope = get("turbo.rise_rpm_slope");
  e.spool_feedback = get("turbo.spool_feedback");
  e.tau_second = get("turbo.tau_second"), e.tau_fall = get("turbo.tau_fall");
  e.tau_pressure = get("turbo.tau_pressure");
  e.plenum_gain_kPa = get("turbo.plenum_gain");
  e.plenum_throttle_scale_pct = get("turbo.plenum_throttle_scale");
  e.tau_deficit = get("turbo.tau_deficit");
  e.rpm_reference = get("turbo.rpm_reference"), e.pressure_min_kPa = get("turbo.pressure_min");
  e.capacity_extrapolation_rpm = get("turbo.capacity_extrapolation_rpm");
  e.capacity_throttle_start_pct = get("turbo.capacity_throttle_start");
  e.capacity_throttle_end_pct = get("turbo.capacity_throttle_end");
  p.gears = vec("gear");
  p.final_drive = get("final_drive"), p.efficiency = get("efficiency");
  p.I_engine = get("I_engine");
  p.I_wheel_f = get("I_wheel_f"), p.I_wheel_r = get("I_wheel_r_wheel");
  p.r_f = get("r_f"), p.r_r = get("r_r");
  if (v.count("r_scale.n")) {
    std::vector<double> xs, ys;
    const int n = static_cast<int>(get("r_scale.n"));
    for (int i = 0; i < n; ++i) xs.push_back(get("r_scale.x" + std::to_string(i))), ys.push_back(get("r_scale.y" + std::to_string(i)));
    p.r_scale = SmoothTable1D(xs, ys, opt("r_scale.frac", 0.1)), p.has_r_scale = true;
  }
  p.lsd_preload = get("lsd.preload"), p.lsd_lock_drive = get("lsd.lock_drive");
  p.lsd_lock_coast = get("lsd.lock_coast");
  p.lsd_model = static_cast<int>(opt("lsd.model", 0.0));
  if (p.lsd_model == 1) {
    p.lsd_static_ratio = get("lsd.static_ratio"), p.lsd_stick_band = get("lsd.stick_band_radps");
    p.lsd_capacity_tau = get("lsd.capacity_tau_s"), p.lsd_capacity_release_tau = get("lsd.capacity_release_tau_s");
    p.lsd_input_carrier = get("lsd.input_carrier") > 0.5;
    if (!(p.lsd_static_ratio >= 1.0) || !(p.lsd_stick_band > 0.0) || !(p.lsd_capacity_tau > 0.0) ||
        !(p.lsd_capacity_release_tau > 0.0))
      throw std::invalid_argument("lsd: static_ratio >= 1, stick_band_radps > 0 and capacity time constants > 0");
  } else if (p.lsd_model != 0) {
    throw std::invalid_argument("lsd.model must be 0 (legacy) or 1 (stick-slip)");
  }
  p.brake_Nm_per_bar = get("brake_Nm_per_bar"), p.p_max_bar = get("p_max_bar");
  p.throttle_min = get("throttle_min"), p.throttle_max = get("throttle_max");
  p.w_slip = opt("w_slip", p.w_slip), p.slip_frac = opt("slip_frac", p.slip_frac);
  p.cut_drag_scale = opt("eng.shift_cut_drag_scale", p.cut_drag_scale);
  p.w_p_rate = opt("w_p_rate", p.w_p_rate), p.w_throttle_rate = opt("w_throttle_rate", p.w_throttle_rate);
  p.p_rate_rise_bar_s = opt("p_rate_rise_bar_s", p.p_rate_rise_bar_s);
  p.p_rate_fall_bar_s = opt("p_rate_fall_bar_s", p.p_rate_fall_bar_s);
  p.shift_width_m = opt("shift_width_m", p.shift_width_m);
  return p;
}

}  // namespace tam::ocd::lap_models
