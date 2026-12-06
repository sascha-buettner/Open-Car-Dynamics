// Copyright 2026 TUM Autonomous Motorsport
#pragma once
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "ocd_lap_models_cpp/mf62.hpp"
#include "ocd_point_mass_model_cpp/point_mass_diamond.hpp"
#include "ocd_point_mass_model_cpp/smooth_table.hpp"

namespace tam::ocd::lap_models
{
using point_mass::kGravity;
using point_mass::SmoothTable1D;
using point_mass::square;
using point_mass::TrackPoint;

/// Smooth table lookup of any scalar type.
inline double lookup(const SmoothTable1D & t, double x) { return t(x); }
template <int N>
Dual2<N> lookup(const SmoothTable1D & t, const Dual2<N> & x)
{
  double f, f1, f2;
  t.eval(x.v, f, f1, f2);
  return point_mass::chain(x, f, f1, f2);
}

/// Parameters of the lap-time vehicle models (single and double track with quasi-static loads).
///
/// The quasi-static wheel loads, camber and wheel steering angles are the functional forms of the
/// fits to simulator runs in the
/// body specific forces ax, ay (ay > 0 left turn), vx and the steering angle delta; wheel order
/// FL FR RL RR, axle order F R, s_i = +1 left / -1 right, d_i = +1 FL RR / -1 FR RL:
///
///   Fz_i = c_i g_n / g + vx^2 / 2 (a0 + a1 ax + a2 vx^2 / 1000 + a3 ay^2 / 100 + s_i y)_axle
///          -+ m ax kx / 2 (front -, rear +) - s_i m ay (k + kv vx^2 / 1000 + k2 ay^2 / 100)_axle
///          + d_i (w1 delta + w3 delta^3) + q_axle ay^2 - s_i x_axle m ax ay / g
///   gamma_i = camber_i . (1, ay, ay^2, ay^3, ax, vx^2, ay vx^2, delta, delta^2)  (tire inclination)
///   delta_i = steer_i . (1, delta, delta^2, delta^3)                          (road wheel angle)
/// Optional aero law (parameter 'aero.c_l' present): the simulator's lift law added to the loads,
///   D = -rho A (c_l + c_l,delta(vx)) vx^2 / 2,   x_cp = center + center_shift(theta),
///   front axle D (L - a + x_cp) / L, rear axle D (a - x_cp) / L, half per wheel,
///   theta = pitch . (1, ax, vx^2/1e3, ay^2/1e2, ax^2/1e2, (vx^2/1e3)^2, ax vx^2/1e3, ay^2/1e2 vx^2/1e3, ax^3/1e3,
///                    (ay^2/1e2)^2)  (quasi-static pitch angle);
/// the polynomial terms above are then the rest of the loads (mechanical transfer, aero corrections).
/// Vehicle values have no defaults: NaN until loaded from a parameter file.
inline constexpr double kUnset = std::numeric_limits<double>::quiet_NaN();

struct LapVehicleParams
{
  static constexpr int kCamberTerms = 9, kSteerTerms = 4;
  // mass and geometry
  double m{0}, Iz{0};
  double L{0}, a{0};  // wheelbase, CoG to front axle
  double T_f{0}, T_r{0};
  // drag 0.5 rho CDA vx^2
  double rho{kUnset}, CDA{0};
  // quasi-static wheel loads
  std::array<double, 4> c_static{};
  std::array<double, 2> a0{}, a1{}, a2{}, a3{}, y_asym{}, k_lat{}, k_lat_v{}, k_lat_2{}, q_ay2{}, x_axay{};
  double kx{0}, w1{0}, w3{0};
  // tires: MF6.2 per axle, relative inflation pressure, camber and steering per wheel
  Mf62Coefficients tire_f, tire_r;
  double dp_f{0}, dp_r{0};
  std::array<std::array<double, kCamberTerms>, 4> camber{};
  std::array<std::array<double, kSteerTerms>, 4> steer{};
  double c_rr{0};  // rolling resistance c_rr Fz per wheel
  // actuators
  double delta_max{kUnset}, delta_rate_max{kUnset};
  double tau_drive{kUnset}, tau_brake{kUnset};
  double brake_front{kUnset};  // front share of the brake torque (static bias)
  // rate-limited actuation (Actuation::kRate): brake force rates per wheel (kN/s, the brake pressure servo's
  // piston rates through the brake torque constant), turbo boost: the drive force is limited to
  // D_max (boost_floor + (1 - boost_floor) b), the boost b follows the drive demand D / D_max with boost_tau
  double brake_rate_up{kUnset}, brake_rate_down{kUnset}, boost_floor{kUnset}, boost_tau{kUnset};
  // rotating inertia per wheel (kg m^2) and rolling radii: the brake / drive torque balance of each wheel
  // includes I dv/dt / r^2; the rear wheels' value includes their share of the drivetrain over vx (gear)
  double I_wheel_f{0.0}, r_f{kUnset}, r_r{kUnset};
  SmoothTable1D I_wheel_r;
  bool has_I_wheel_r{false};
  // machine limit: straight-line acceleration ax_machine(vx) after drag and rolling resistance
  SmoothTable1D ax_machine;
  // optional aero law (see above): lift coefficient and area, its increment over vx, the aero centre ahead of the
  // CoG and its shift over the quasi-static pitch angle, the pitch polynomial
  static constexpr int kPitchTerms = 10;
  bool aero_law{false};
  double cl{kUnset}, aero_area{kUnset}, aero_center{kUnset};
  SmoothTable1D cl_delta, center_shift;
  std::array<double, kPitchTerms> pitch{};
  // stable side of the tire peaks: |slip| <= kappa_max (bounds), |slip angle| <= alpha_max (path rows);
  // wheels on the ground: Fz >= Fz_min (path rows; the tire model has no meaning at negative load)
  double kappa_max{kUnset}, alpha_max{kUnset}, Fz_min{50.0};
  // braking side of the slip bound (kappa >= -kappa_brake); the simulator's pitch / wheel-slip oscillation
  // in heavy braking leaves its stable mean slip well below the peak (0 or less: kappa_max)
  double kappa_brake{0.0};
  // regularisation (time integrals): steering rate, command - state of the drive / brake forces, drive
  // and brake force at the same time (kN^2)
  double w_steer_rate{0.0}, w_command{0.0}, w_drive_brake{0.0};

  /// From name -> value entries (a private parameter file).
  static LapVehicleParams from_map(const std::map<std::string, double> & v);
};

enum class Fidelity { kSingleTrack, kDoubleTrack };
enum class Braking { kStaticBias, kPerWheel };
/// kLag: drive / brake forces follow commands with lags; kRate: brake forces driven by rate-limited rates (brake
/// pressure servo), drive force limited by a turbo boost state.
enum class Actuation { kLag, kRate };

/// Axle downforces (front, rear) of the optional aero law from vx and the body specific forces.
template <class T>
void aero_law_axles(const LapVehicleParams & p, const T & vx, const T & ax, const T & ay, T & front, T & rear)
{
  const T v2 = vx * vx / 1e3, a2 = ay * ay / 1e2;
  const T f[LapVehicleParams::kPitchTerms] = {T(1.0), ax, v2, a2, ax * ax / 1e2, v2 * v2, ax * v2, a2 * v2,
                                               ax * ax * ax / 1e3, a2 * a2};
  T theta(0.0);
  for (int k = 0; k < LapVehicleParams::kPitchTerms; ++k) theta = theta + p.pitch[k] * f[k];
  const T D = -0.5 * p.rho * p.aero_area * (p.cl + lookup(p.cl_delta, vx)) * vx * vx;
  const T x_cp = p.aero_center + lookup(p.center_shift, theta);
  front = D * ((p.L - p.a + x_cp) / p.L);
  rear = D - front;
}

/// Wheel loads, slip angles and MF6.2 forces of the quasi-static wheels and their sums at the CoG.
template <class T>
struct WheelForceSums
{
  T Fx_sum{0.0}, Fy_sum{0.0}, Mz{0.0};  // tire forces minus rolling resistance (body frame), yaw moment
  T F_drag{0.0}, F_L{0.0};              // drag, total downforce
  T tire_row[4]{};                      // tire Fx per slip variable (per axle or wheel)
  T alpha_row[4]{};                     // 100 (alpha_max^2 - alpha^2) per slip variable
  T load_row[4]{};                      // (Fz - Fz_min) / 1000 per wheel
};

/// Wheel quantities (for analysis): loads, slip angles, slips, camber, tire-frame forces.
struct Wheels
{
  std::array<double, 4> Fz{}, alpha{}, kappa{}, gamma{}, Fx{}, Fy{};
};

/// The forces of the four quasi-static wheels at body velocities (vx, vy) of the CoG, yaw rate r,
/// steering angle delta, slips kap (per axle: single track, per wheel: double track) and the
/// specific forces (ax_lt, ay_lt) of the quasi-static loads, camber and steering kinematics, with
/// the normal acceleration g_n (gravity and the ribbon's vertical curvature). Single track: both wheels of an
/// axle at the axle's mean angle, no track width (no yaw moment from the left / right difference).
template <bool kDouble, class T, class G>
WheelForceSums<T> wheel_forces(
  const LapVehicleParams & p, const T & vx, const T & vy, const T & r, const T & delta, const T * kap,
  const T & ax_lt, const T & ay_lt, const G & g_n, Wheels * wheels = nullptr)
{
  using std::atan;
  using std::cos;
  using std::sin;
  const double b = p.L - p.a;
  WheelForceSums<T> out;
    // drag, quasi-static wheel loads (with the total downforce for the machine row)
    const T vx2 = square(vx);
    out.F_drag = 0.5 * p.rho * p.CDA * vx2;
    const T ax_g = ax_lt * (p.m / kGravity);
    T aero_axle[2] = {T(0.0), T(0.0)};
    if (p.aero_law) {
      aero_law_axles(p, vx, ax_lt, ay_lt, aero_axle[0], aero_axle[1]);
      out.F_L += aero_axle[0] + aero_axle[1];
    }
    T Fz[4];
    for (int i = 0; i < 4; ++i) {
      const int ax_i = i / 2;
      const double s_i = i % 2 == 0 ? 1.0 : -1.0, d_i = (i == 0 || i == 3) ? 1.0 : -1.0;
      const T aero = p.a0[ax_i] + p.a1[ax_i] * ax_lt + p.a2[ax_i] * vx2 / 1000.0 +
                     p.a3[ax_i] * square(ay_lt) / 100.0;
      out.F_L += 0.5 * vx2 * aero;
      Fz[i] = p.c_static[i] * (g_n / kGravity) + 0.5 * vx2 * (aero + s_i * p.y_asym[ax_i]) +
              (ax_i == 0 ? -0.5 : 0.5) * p.m * ax_lt * p.kx -
              s_i * p.m * ay_lt *
                (p.k_lat[ax_i] + p.k_lat_v[ax_i] * vx2 / 1000.0 + p.k_lat_2[ax_i] * square(ay_lt) / 100.0) +
              d_i * (p.w1 * delta + p.w3 * delta * square(delta)) + p.q_ay2[ax_i] * square(ay_lt) -
              s_i * p.x_axay[ax_i] * ax_g * ay_lt + 0.5 * aero_axle[ax_i];
      out.load_row[i] = (Fz[i] - p.Fz_min) / 1000.0;
    }

    // wheel positions (FL, FR, RL, RR); road wheel angles and camber from the fits. Single track:
    // both wheels of an axle at the axle's mean angle (toe and Ackermann cancel), no track width.
    const double xw[4] = {p.a, p.a, -b, -b};
    const double yw[4] = {kDouble ? 0.5 * p.T_f : 0.0, kDouble ? -0.5 * p.T_f : 0.0,
                          kDouble ? 0.5 * p.T_r : 0.0, kDouble ? -0.5 * p.T_r : 0.0};
    const T d2 = square(delta), d3 = d2 * delta;
    T dw[4];
    for (int i = 0; i < 4; ++i) {
      const auto & c = p.steer[i];
      dw[i] = c[0] + c[1] * delta + c[2] * d2 + c[3] * d3;
    }
    if constexpr (!kDouble) {
      dw[0] = dw[1] = 0.5 * (dw[0] + dw[1]);
      dw[2] = dw[3] = 0.5 * (dw[2] + dw[3]);
    }
    const T ay2 = square(ay_lt);
    const T feat[LapVehicleParams::kCamberTerms] = {T(1.0), ay_lt, ay2, ay2 * ay_lt, ax_lt, vx2, ay_lt * vx2,
                                                    delta, d2};

    for (int i = 0; i < 4; ++i) {
      const T cd = cos(dw[i]), sd = sin(dw[i]);
      const T vwx = vx - r * yw[i], vwy = vy + r * xw[i];
      const T vtx = cd * vwx + sd * vwy, vty = -sd * vwx + cd * vwy;
      const T alpha = -atan(vty / vtx);
      const bool right = i % 2 == 1;
      const T kappa = kDouble ? kap[i] : kap[i / 2];
      T gamma(0.0);
      for (int f = 0; f < LapVehicleParams::kCamberTerms; ++f)
        if (p.camber[i][f] != 0.0) gamma += p.camber[i][f] * feat[f];
      T fx, fy;
      mf62_eval(i < 2 ? p.tire_f : p.tire_r, Fz[i], right ? -alpha : alpha, kappa, gamma,
                i < 2 ? p.dp_f : p.dp_r, fx, fy);
      if (right) fy = -fy;
      const T Fxb = cd * fx - sd * fy, Fyb = sd * fx + cd * fy;
      out.Fx_sum += Fxb - p.c_rr * Fz[i];
      out.Fy_sum += Fyb;
      out.Mz += xw[i] * Fyb - yw[i] * Fxb;
      if (kDouble || !right) out.alpha_row[kDouble ? i : i / 2] = 100.0 * (square(p.alpha_max) - square(alpha));
      if (kDouble)
        out.tire_row[i] = fx;
      else if (right)
        out.tire_row[i / 2] += fx;
      else
        out.tire_row[i / 2] = fx;
      if (wheels) {
        wheels->Fz[i] = value(Fz[i]), wheels->alpha[i] = value(alpha);
        wheels->kappa[i] = value(kappa), wheels->gamma[i] = value(gamma);
        wheels->Fx[i] = value(fx), wheels->Fy[i] = value(fy);
      }
    }
  return out;
}

/// Lap-time vehicle in the curvilinear frame of the track, s as the independent variable:
///
///   x = (vx, vy, r, n, xi, delta, D, B_1..nb[, b])  body velocities at the CoG, yaw rate, lateral
///       offset, heading to the centre line, steering angle, drive force (sum of the rear wheels,
///       kN, lag tau_drive to its command), brake force(s) (kN, lag tau_brake, or Actuation::kRate:
///       their rates as controls): one total force with the static bias, or one per wheel; kRate: the
///       turbo boost b in [0, 1]
///   u = (delta_rate, D_cmd, B_cmd_1..nb | B_rate_1..nb, kappa_1..nk, ax_lt, ay_lt)
///   The brake and drive forces are torques at the wheel over the rolling radius; with rotating inertia the
///   tire force of a wheel is that minus I dvx/dt / r^2.
///       longitudinal slips (per axle: single track, per wheel: double track) and the specific
///       forces of the quasi-static load transfer are algebraic: path rows tie them to the forces
///   path (= 0): tire Fx of each slip variable - the wheel's drive and brake force (quasi-static
///       wheel, open differential), ax_lt and ay_lt - the specific forces;
///   path (>= 0): machine limit - D; alpha_max^2 - alpha^2 per slip variable (stable side of the
///       lateral peak; the slips are bounded to |kappa| <= kappa_max for the longitudinal one);
///       Fz - Fz_min per wheel
///
/// Single track: the two wheels of an axle share slip angle and slip but carry their own loads
/// (lateral load transfer), camber and (mirrored) tire evaluation; no yaw moment from the track
/// width, the axle's mean steering angle. Double track: wheel positions, per-wheel steering angles,
/// per-wheel slips and the yaw moment of all forces. MF6.2 forces as the simulator evaluates them.
template <Fidelity F, Braking B = Braking::kStaticBias, Actuation A = Actuation::kLag>
class LapVehicle
{
public:
  static constexpr bool kDouble = F == Fidelity::kDoubleTrack;
  static constexpr bool kPerWheel = B == Braking::kPerWheel;
  static constexpr bool kRates = A == Actuation::kRate;
  static_assert(kDouble || !kPerWheel, "per-wheel braking needs the double track");
  static constexpr int nb = kPerWheel ? 4 : 1;
  static constexpr int nk = kDouble ? 4 : 2;
  static constexpr int nx = 7 + nb + (kRates ? 1 : 0);
  static constexpr int kBoost = 7 + nb;  // kRates only
  static constexpr int nu = 2 + nb + nk + 2;
  static constexpr int nz = nx + nu;
  static constexpr int npath = 2 * nk + 7;
  // state indices
  static constexpr int kVx = 0, kVy = 1, kR = 2, kN = 3, kXi = 4, kDelta = 5, kD = 6, kB = 7;
  // control indices
  static constexpr int kSteerRate = 0, kDcmd = 1, kBcmd = 2, kKappa = 2 + nb, kAxLt = 2 + nb + nk,
                       kAyLt = kAxLt + 1;
  // path rows
  static constexpr int kRowTire = 0, kRowAx = nk, kRowAy = nk + 1, kRowMachine = nk + 2,
                       kRowAlpha = nk + 3, kRowLoad = 2 * nk + 3;
  static constexpr double kKilo = 1000.0;

  explicit LapVehicle(LapVehicleParams p) : p_(std::move(p)) {}
  const LapVehicleParams & params() const { return p_; }

  /// Path row bounds: equalities 0, the machine, slip angle and wheel load rows >= 0.
  static void path_bounds(double * lb, double * ub)
  {
    for (int i = 0; i < npath; ++i) lb[i] = ub[i] = 0.0;
    ub[kRowMachine] = 1e20;
    for (int i = 0; i < nk; ++i) ub[kRowAlpha + i] = 1e20;
    for (int i = 0; i < 4; ++i) ub[kRowLoad + i] = 1e20;
  }

  using Wheels = lap_models::Wheels;

  /// Names of x then u (warm-start channels).
  static std::vector<std::string> channels()
  {
    std::vector<std::string> x = {"vx", "vy", "r", "n", "xi", "delta", "D"};
    std::vector<std::string> u = {"steer_rate", "D_cmd"};
    const char * wheels[4] = {"FL", "FR", "RL", "RR"};
    const std::string cmd = kRates ? "B_rate" : "B_cmd";
    if constexpr (kPerWheel) {
      for (auto w : wheels) x.push_back(std::string("B_") + w);
      for (auto w : wheels) u.push_back(cmd + "_" + w);
    } else {
      x.push_back("B");
      u.push_back(cmd);
    }
    if constexpr (kRates) x.push_back("boost");
    if constexpr (kDouble)
      for (auto w : wheels) u.push_back(std::string("kappa_") + w);
    else
      u.push_back("kappa_f"), u.push_back("kappa_r");
    u.push_back("ax_lt"), u.push_back("ay_lt");
    x.insert(x.end(), u.begin(), u.end());
    return x;
  }

  /// Bounds of x then u at a node with the lateral bounds [n_lo, n_hi].
  void variable_bounds(double n_lo, double n_hi, double * lb, double * ub) const
  {
    const auto & p = p_;
    auto set = [&](int i, double lo, double hi) { lb[i] = lo, ub[i] = hi; };
    set(kVx, 3.0, 95.0), set(kVy, -15.0, 15.0), set(kR, -3.0, 3.0), set(kN, n_lo, n_hi);
    set(kXi, -1.2, 1.2), set(kDelta, -p.delta_max, p.delta_max), set(kD, 0.0, 25.0);
    for (int i = 0; i < nb; ++i) set(kB + i, 0.0, 45.0);
    set(nx + kSteerRate, -p.delta_rate_max, p.delta_rate_max), set(nx + kDcmd, 0.0, 25.0);
    if constexpr (kRates) {
      // per wheel, or the total of the static bias (the front wheels' rate limits it)
      const double f = kPerWheel ? 1.0 : 2.0 / p.brake_front;
      for (int i = 0; i < nb; ++i) set(nx + kBcmd + i, -f * p.brake_rate_down, f * p.brake_rate_up);
      set(kBoost, 0.0, 1.0);
    } else {
      for (int i = 0; i < nb; ++i) set(nx + kBcmd + i, 0.0, 45.0);
    }
    const double kb = p.kappa_brake > 0.0 ? p.kappa_brake : p.kappa_max;
    for (int i = 0; i < nk; ++i) set(nx + kKappa + i, -kb, p.kappa_max);
    set(nx + kAxLt, -60.0, 60.0), set(nx + kAyLt, -70.0, 70.0);
  }

  /// ds/dt at a node (lap time).
  static double s_dot(const double * x, const TrackPoint & t)
  {
    return (x[kVx] * std::cos(x[kXi]) - x[kVy] * std::sin(x[kXi])) / (1.0 - x[kN] * t.Omega_z);
  }

  /// dx/ds, the objective integrand q (time + regularisation) and the path rows.
  template <class T>
  void eval(const T * x, const T * u, const TrackPoint & t, T * dx, T & q, T * path,
            Wheels * wheels = nullptr) const
  {
    using std::atan;
    using std::cos;
    using std::sin;
    const auto & p = p_;
    const T & vx = x[kVx];
    const T & vy = x[kVy];
    const T & r = x[kR];
    const T & n = x[kN];
    const T & xi = x[kXi];
    const T & delta = x[kDelta];
    const T & D = x[kD];
    const T & ax_lt = u[kAxLt];
    const T & ay_lt = u[kAyLt];
    const double b = p.L - p.a;

    const T cos_xi = cos(xi), sin_xi = sin(xi);
    const T s_dot = (vx * cos_xi - vy * sin_xi) / (1.0 - n * t.Omega_z);
    const T inv_s_dot = 1.0 / s_dot;

    // gravity on the slope (mu) and banking (phi) in the body frame; the normal acceleration: gravity's normal part
    // minus the centripetal acceleration over the ribbon's vertical curvature (the point mass's V_omega,
    // (-Omega_x sin chi + Omega_y cos chi) s_dot V, with V cos chi = vx cos xi - vy sin xi)
    const double sm = std::sin(t.mu), cm = std::cos(t.mu), sp = std::sin(t.phi);
    const T gx = kGravity * (sm * cos_xi - cm * sp * sin_xi);
    const T gy = -kGravity * (sm * sin_xi + cm * sp * cos_xi);
    const T V_omega = (t.Omega_y * (vx * cos_xi - vy * sin_xi) - t.Omega_x * (vx * sin_xi + vy * cos_xi)) * s_dot;
    const T g_n = kGravity * cm * std::cos(t.phi) - V_omega;

    T kap[4];
    for (int i = 0; i < nk; ++i) kap[i] = u[kKappa + i];
    const auto f = wheel_forces<kDouble>(p, vx, vy, r, delta, kap, ax_lt, ay_lt, g_n, wheels);
    T Fx_sum = f.Fx_sum - f.F_drag;
    const T & Fy_sum = f.Fy_sum;
    const T & Mz = f.Mz;
    const T & F_drag = f.F_drag;
    const T & F_L = f.F_L;
    const T * tire_row = f.tire_row;
    for (int i = 0; i < nk; ++i) path[kRowAlpha + i] = f.alpha_row[i];
    for (int i = 0; i < 4; ++i) path[kRowLoad + i] = f.load_row[i];

    // wheel drive and brake forces (N): open differential, static bias or per wheel
    const T Dn = kKilo * D;
    T target[4];
    if constexpr (kPerWheel) {
      for (int i = 0; i < 4; ++i) target[i] = -kKilo * x[kB + i];
      target[2] += 0.5 * Dn;
      target[3] += 0.5 * Dn;
    } else {
      const T Bn = kKilo * x[kB];
      if constexpr (kDouble) {
        target[0] = target[1] = -0.5 * p.brake_front * Bn;
        target[2] = target[3] = 0.5 * Dn - 0.5 * (1.0 - p.brake_front) * Bn;
      } else {
        target[0] = -p.brake_front * Bn;
        target[1] = Dn - (1.0 - p.brake_front) * Bn;
      }
    }
    path[kRowAx] = ax_lt - Fx_sum / p.m;
    path[kRowAy] = ay_lt - Fy_sum / p.m;
    // rotating inertia (equivalent masses of the wheels incl. the drivetrain share at the rear)
    const T I_r = p.has_I_wheel_r ? lookup(p.I_wheel_r, vx) : T(0.0);
    const double m_f = p.I_wheel_f / (p.r_f * p.r_f);
    const T m_r = I_r / (p.r_r * p.r_r);
    const T ax_mach = lookup(p.ax_machine, vx);
    const T D_max = (p.m + 2.0 * m_f + 2.0 * m_r) * ax_mach + F_drag + p.c_rr * (p.m * g_n + F_L);
    if constexpr (kRates)
      path[kRowMachine] = (D_max * (p.boost_floor + (1.0 - p.boost_floor) * x[kBoost]) - Dn) / kKilo;
    else
      path[kRowMachine] = (D_max - Dn) / kKilo;

    // dynamics in time, then in s
    T xd[nx];
    xd[kVx] = Fx_sum / p.m + gx + vy * r;
    // tire force of each slip variable = drive - brake - spin-up of the wheel (axle)
    if constexpr (kDouble) {
      for (int i = 0; i < 4; ++i) target[i] -= (i < 2 ? T(m_f) : m_r) * xd[kVx];
    } else {
      target[0] -= 2.0 * m_f * xd[kVx];
      target[1] -= 2.0 * m_r * xd[kVx];
    }
    for (int i = 0; i < nk; ++i) path[kRowTire + i] = (tire_row[i] - target[i]) / kKilo;
    xd[kVy] = Fy_sum / p.m + gy - vx * r;
    xd[kR] = Mz / p.Iz;
    xd[kN] = vx * sin_xi + vy * cos_xi;
    xd[kXi] = r - t.Omega_z * s_dot;
    xd[kDelta] = u[kSteerRate];
    xd[kD] = (u[kDcmd] - D) / p.tau_drive;
    if constexpr (kRates) {
      for (int i = 0; i < nb; ++i) xd[kB + i] = u[kBcmd + i];
      xd[kBoost] = (Dn / D_max - x[kBoost]) / p.boost_tau;
    } else {
      for (int i = 0; i < nb; ++i) xd[kB + i] = (u[kBcmd + i] - x[kB + i]) / p.tau_brake;
    }
    for (int i = 0; i < nx; ++i) dx[i] = xd[i] * inv_s_dot;

    T reg = p.w_steer_rate * square(u[kSteerRate]) + p.w_command * square(u[kDcmd] - D);
    for (int i = 0; i < nb; ++i) {
      // kRates: the brake force rates in 100 kN/s
      reg += p.w_command * (kRates ? square(0.01 * u[kBcmd + i]) : square(u[kBcmd + i] - x[kB + i]));
      reg += p.w_drive_brake * D * x[kB + i];
    }
    q = inv_s_dot * (1.0 + reg);
  }

private:
  LapVehicleParams p_;
};

inline LapVehicleParams LapVehicleParams::from_map(const std::map<std::string, double> & v)
{
  auto get = [&](const std::string & k) {
    const auto it = v.find(k);
    if (it == v.end()) throw std::invalid_argument("LapVehicleParams: missing " + k);
    return it->second;
  };
  auto opt = [&](const std::string & k, double fallback) {
    const auto it = v.find(k);
    return it == v.end() ? fallback : it->second;
  };
  // tables as '<name>.n', '<name>.x<i>', '<name>.y<i>', '<name>.frac'
  auto table = [&](const std::string & k) {
    const int n = static_cast<int>(get(k + ".n"));
    std::vector<double> xs(n), ys(n);
    for (int i = 0; i < n; ++i) {
      xs[i] = get(k + ".x" + std::to_string(i));
      ys[i] = get(k + ".y" + std::to_string(i));
    }
    return SmoothTable1D(xs, ys, opt(k + ".frac", 0.05));
  };
  LapVehicleParams p;
  p.m = get("m"), p.Iz = get("Iz"), p.L = get("L"), p.a = get("a");
  p.T_f = get("T_f"), p.T_r = get("T_r");
  p.rho = get("rho"), p.CDA = get("CDA");
  const char * wheels[4] = {"FL", "FR", "RL", "RR"};
  const char * axles[2] = {"F", "R"};
  for (int i = 0; i < 4; ++i) p.c_static[i] = get(std::string("loads.c_") + wheels[i]);
  for (int j = 0; j < 2; ++j) {
    const std::string A = axles[j];
    p.a0[j] = get("loads.a" + A + "0"), p.a1[j] = opt("loads.a" + A + "1", 0.0);
    p.a2[j] = opt("loads.a" + A + "2", 0.0), p.a3[j] = opt("loads.a" + A + "3", 0.0);
    p.y_asym[j] = opt("loads.y" + A, 0.0), p.k_lat[j] = get("loads.k" + A);
    p.k_lat_v[j] = opt("loads.k" + A + "v", 0.0), p.k_lat_2[j] = opt("loads.k" + A + "2", 0.0);
    p.q_ay2[j] = opt("loads.q" + A, 0.0), p.x_axay[j] = opt("loads.x" + A, 0.0);
  }
  p.kx = get("loads.kx"), p.w1 = opt("loads.w1", 0.0), p.w3 = opt("loads.w3", 0.0);
  p.tire_f = Mf62Coefficients::from_map(v, "tire_f."), p.tire_r = Mf62Coefficients::from_map(v, "tire_r.");
  p.dp_f = opt("dp_f", 0.0), p.dp_r = opt("dp_r", 0.0);
  const char * camber_terms[LapVehicleParams::kCamberTerms] = {"1", "ay", "ay2", "ay3", "ax", "v2", "ayv2", "delta", "delta2"};
  const char * steer_terms[LapVehicleParams::kSteerTerms] = {"1", "delta", "delta2", "delta3"};
  for (int i = 0; i < 4; ++i) {
    for (int f = 0; f < LapVehicleParams::kCamberTerms; ++f)
      p.camber[i][f] = opt(std::string("camber.") + wheels[i] + "." + camber_terms[f], 0.0);
    for (int f = 0; f < LapVehicleParams::kSteerTerms; ++f)
      p.steer[i][f] = opt(std::string("steer.") + wheels[i] + "." + steer_terms[f], 0.0);
  }
  p.c_rr = get("c_rr");
  p.delta_max = get("delta_max"), p.delta_rate_max = get("delta_rate_max");
  p.tau_drive = get("tau_drive"), p.tau_brake = get("tau_brake");
  p.brake_front = get("brake_front");
  p.brake_rate_up = opt("brake_rate_up", kUnset), p.brake_rate_down = opt("brake_rate_down", kUnset);
  p.boost_floor = opt("boost_floor", kUnset), p.boost_tau = opt("boost_tau", kUnset);
  p.I_wheel_f = opt("I_wheel_f", 0.0), p.r_f = opt("r_f", kUnset), p.r_r = opt("r_r", kUnset);
  if (v.count("I_wheel_r.n")) p.I_wheel_r = table("I_wheel_r"), p.has_I_wheel_r = true;
  p.ax_machine = table("ax_machine");
  if (v.count("aero.c_l")) {
    const char * pitch_terms[LapVehicleParams::kPitchTerms] = {"1", "ax", "v2", "ay2", "ax2", "v4", "axv2", "ay2v2",
                                                               "ax3", "ay4"};
    p.aero_law = true;
    p.cl = get("aero.c_l"), p.aero_area = get("aero.A"), p.aero_center = get("aero.center");
    p.cl_delta = table("aero.cl_delta"), p.center_shift = table("aero.center_shift");
    for (int k = 0; k < LapVehicleParams::kPitchTerms; ++k) p.pitch[k] = get(std::string("aero.pitch.") + pitch_terms[k]);
  }
  p.kappa_max = get("kappa_max"), p.alpha_max = get("alpha_max"), p.Fz_min = opt("Fz_min", 50.0);
  p.kappa_brake = opt("kappa_brake", 0.0);
  p.w_steer_rate = opt("w_steer_rate", 0.0), p.w_command = opt("w_command", 0.0);
  p.w_drive_brake = opt("w_drive_brake", 0.0);
  return p;
}

}  // namespace tam::ocd::lap_models
