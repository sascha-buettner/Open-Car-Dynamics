// Copyright 2026 TUM Autonomous Motorsport
#pragma once
#include <string>
#include <vector>

#include "ocd_lap_models_cpp/lap_vehicle.hpp"
#include "ocd_point_mass_model_cpp/point_mass_diamond.hpp"

namespace tam::ocd::lap_models
{
/// Point mass with quasi-steady vehicle limits: the states, kinematics and objective of the
/// raceline point mass on the 3D track (point_mass::PointMassDiamond), and at every node the
/// quasi-steady single or double track of LapVehicle as algebraic equations instead of the GGGV:
///
///   x = (V, n, chi, ax, ay),  u = (jx, jy, beta, delta, D, B_1..nb, kappa_1..nk)
///   path (= 0): the tire forces minus drag and rolling resistance equal m times the apparent
///       acceleration of the point mass turned into the body by the sideslip beta (x, y), the yaw
///       moment equals Iz times the yaw acceleration of the path, the tire Fx of each slip variable
///       equals the wheel's drive / brake force;
///   path (>= 0): machine limit - D, alpha_max^2 - alpha^2 per slip variable, Fz - Fz_min per wheel.
///
/// Loads, camber and wheel angles follow the apparent specific forces (quasi-static); the yaw
/// rate is that of the path (ay / V), the sideslip is quasi-steady (no sideslip dynamics).
template <Fidelity F, Braking B = Braking::kStaticBias>
class QssPointMass
{
public:
  static constexpr bool kDouble = F == Fidelity::kDoubleTrack;
  static constexpr bool kPerWheel = B == Braking::kPerWheel;
  static_assert(kDouble || !kPerWheel, "per-wheel braking needs the double track");
  static constexpr int nb = kPerWheel ? 4 : 1;
  static constexpr int nk = kDouble ? 4 : 2;
  static constexpr int nx = 5;
  static constexpr int nu = 5 + nb + nk;
  static constexpr int nz = nx + nu;
  static constexpr int npath = 8 + 2 * nk;
  static constexpr int kV = 0, kN = 1, kChi = 2, kAx = 3, kAy = 4;
  static constexpr int kJx = 0, kJy = 1, kBeta = 2, kDelta = 3, kD = 4, kB = 5, kKappa = 5 + nb;
  static constexpr int kRowFx = 0, kRowFy = 1, kRowMz = 2, kRowTire = 3, kRowMachine = 3 + nk,
                       kRowAlpha = 4 + nk, kRowLoad = 4 + 2 * nk;
  static constexpr double kKilo = 1000.0;
  using Wheels = lap_models::Wheels;

  /// pm: the point-mass parameters (CoG height, Iz, jerk weights, simplifications); its limit tables
  /// are not used.
  QssPointMass(LapVehicleParams p, point_mass::PointMassParams pm)
  : p_(std::move(p)), pm_(dummy_params(pm), dummy_limits())
  {
  }
  const LapVehicleParams & params() const { return p_; }

  static void path_bounds(double * lb, double * ub)
  {
    for (int i = 0; i < npath; ++i) lb[i] = ub[i] = 0.0;
    ub[kRowMachine] = 1e20;
    for (int i = 0; i < nk; ++i) ub[kRowAlpha + i] = 1e20;
    for (int i = 0; i < 4; ++i) ub[kRowLoad + i] = 1e20;
  }

  /// Names of x then u (warm-start channels).
  static std::vector<std::string> channels()
  {
    std::vector<std::string> c = {"V", "n", "chi", "ax", "ay", "jx", "jy", "beta", "delta", "D"};
    const char * wheels[4] = {"FL", "FR", "RL", "RR"};
    if constexpr (kPerWheel)
      for (auto w : wheels) c.push_back(std::string("B_") + w);
    else
      c.push_back("B");
    if constexpr (kDouble)
      for (auto w : wheels) c.push_back(std::string("kappa_") + w);
    else
      c.push_back("kappa_f"), c.push_back("kappa_r");
    return c;
  }

  /// Bounds of x then u at a node with the lateral bounds [n_lo, n_hi].
  void variable_bounds(double n_lo, double n_hi, double * lb, double * ub) const
  {
    auto set = [&](int i, double lo, double hi) { lb[i] = lo, ub[i] = hi; };
    set(kV, 3.0, 95.0), set(kN, n_lo, n_hi), set(kChi, -1.2, 1.2), set(kAx, -60.0, 60.0);
    set(kAy, -70.0, 70.0);
    set(nx + kJx, -1000.0, 1000.0), set(nx + kJy, -1000.0, 1000.0);
    set(nx + kBeta, -0.3, 0.3), set(nx + kDelta, -p_.delta_max, p_.delta_max);
    set(nx + kD, 0.0, 25.0);
    for (int i = 0; i < nb; ++i) set(nx + kB + i, 0.0, 45.0);
    const double kb = p_.kappa_brake > 0.0 ? p_.kappa_brake : p_.kappa_max;
    for (int i = 0; i < nk; ++i) set(nx + kKappa + i, -kb, p_.kappa_max);
  }

  /// ds/dt at a node (lap time).
  static double s_dot(const double * x, const TrackPoint & t)
  {
    return x[kV] * std::cos(x[kChi]) / (1.0 - x[kN] * t.Omega_z);
  }

  template <class T>
  void eval(const T * x, const T * u, const TrackPoint & t, T * dx, T & q, T * path,
            Wheels * wheels = nullptr) const
  {
    using std::cos;
    using std::sin;
    const auto & p = p_;
    T q_t, q_reg;
    pm_.dynamics(x, u, t, dx, q_t, q_reg);
    const auto a = pm_.apparent(x, u, t);
    const T & V = x[kV];
    const T & beta = u[kBeta];
    const T cb = cos(beta), sb = sin(beta);
    // the apparent (tire) specific force of the velocity frame in the body frame
    const T a_bx = a.ax * cb - a.ay * sb, a_by = a.ax * sb + a.ay * cb;
    const T vx = V * cb, vy = V * sb, r = x[kAy] / V;
    T kap[4];
    for (int i = 0; i < nk; ++i) kap[i] = u[kKappa + i];
    const auto f = wheel_forces<kDouble>(p, vx, vy, r, u[kDelta], kap, a_bx, a_by, value(a.g), wheels);
    path[kRowFx] = (f.Fx_sum - f.F_drag) / p.m - a_bx;
    path[kRowFy] = f.Fy_sum / p.m - a_by;
    path[kRowMz] = (f.Mz - p.Iz * a.omega_z_dot) / kKilo;

    const T Dn = kKilo * u[kD];
    T target[4];
    if constexpr (kPerWheel) {
      for (int i = 0; i < 4; ++i) target[i] = -kKilo * u[kB + i];
      target[2] += 0.5 * Dn;
      target[3] += 0.5 * Dn;
    } else {
      const T Bn = kKilo * u[kB];
      if constexpr (kDouble) {
        target[0] = target[1] = -0.5 * p.brake_front * Bn;
        target[2] = target[3] = 0.5 * Dn - 0.5 * (1.0 - p.brake_front) * Bn;
      } else {
        target[0] = -p.brake_front * Bn;
        target[1] = Dn - (1.0 - p.brake_front) * Bn;
      }
    }
    for (int i = 0; i < nk; ++i) path[kRowTire + i] = (f.tire_row[i] - target[i]) / kKilo;
    const T D_max = p.m * lookup(p.ax_machine, vx) + f.F_drag + p.c_rr * (p.m * value(a.g) + f.F_L);
    path[kRowMachine] = (D_max - Dn) / kKilo;
    for (int i = 0; i < nk; ++i) path[kRowAlpha + i] = f.alpha_row[i];
    for (int i = 0; i < 4; ++i) path[kRowLoad + i] = f.load_row[i];

    T reg(0.0);
    for (int i = 0; i < nb; ++i) reg += p.w_drive_brake * u[kD] * u[kB + i];
    q = q_t + q_reg + reg / (V * cos(x[kChi]) / (1.0 - x[kN] * t.Omega_z));
  }

private:
  static point_mass::PointMassParams dummy_params(point_mass::PointMassParams pm)
  {
    pm.yaw_moment_limit = false;
    return pm;
  }
  static point_mass::DiamondLimits dummy_limits()
  {
    std::vector<std::vector<double>> tables(3, std::vector<double>(4, 1.0));
    return point_mass::DiamondLimits{
      point_mass::SmoothTables2D({0.0, 100.0}, {0.0, 30.0}, tables, 0.05),
      point_mass::SmoothTable1D({0.0, 100.0}, {1.0, 1.0}, 0.05)};
  }

  LapVehicleParams p_;
  point_mass::PointMassDiamond pm_;
};

}  // namespace tam::ocd::lap_models
