// Copyright 2026 TUM Autonomous Motorsport
#pragma once
// The flagship vehicle (the simulator's vehicle without its communication handler) as one differentiable ODE:
// a separate, templated re-implementation of the simulator's equations for the configuration the flagship runs
// (see params.hpp), evaluated in any scalar type (double, Dual1<N>, Dual2<N>). The simulator's states that this
// configuration integrates (chassis 32, drivetrain 17, steering 2, then the LSD capacity lag) form the state vector.
//
// The tire loads are the only implicit quantity: the simulator iterates the radial contact law
//   rho(Fz; v, p) = soften(Fx(Fz)) * fy_factor(Fy(Fz), rho, Fz) * (rho0 - z_w)
// to convergence each evaluation. Here Fz is an argument of evaluate() and the law's residual an output, so a
// collocation NLP carries Fz as algebraic variables; solve_loads() / xdot() solve it (Newton in double, then one
// Newton step in the scalar type, which gives the exact first derivatives of the implicit loads).
//
// Kinks: exact (the simulator's branches on the value) or smooth (C-infinity replacements of the clamps, the
// max / min / abs, the load-memory and spool-direction switches, the damper curve sign and the end stops).
// Gears, shift cuts and the gear schedule stay discrete inputs.

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "ocd_flagship_ad_cpp/common.hpp"
#include "ocd_flagship_ad_cpp/mf62.hpp"
#include "ocd_flagship_ad_cpp/params.hpp"
#include "ocd_flagship_ad_cpp/tables.hpp"

namespace tam::ocd::flagship_ad
{
namespace sx
{
enum : int {
  x, y, z, psi, phi, theta, vx, vy, vz, r, phid, thetad,
  zw,                // 12..15  wheel heights
  vzw = zw + 4,      // 16..19  wheel vertical speeds
  kap = vzw + 4,     // 20..23  relaxed longitudinal slips
  alp = kap + 4,     // 24..27  relaxed slip angles
  cap = alp + 4,     // 28..31  load-memory capacities
  w_fl = cap + 4,    // 32 front left wheel speed
  w_fr,              // 33
  w_ax,              // 34 rear axle speed
  w_df,              // 35 rear differential speed
  w_dec,             // 36 decoupled engine speed
  m_eng,             // 37 engine torque state
  i_cur,             // 38 gearbox ratio
  i_rate,            // 39 gearbox ratio rate
  boost,             // 40..47 spool_1, spool, integral, core, deficit, demand_filtered, cut_hold_up, cut_hold_down
  overrun = boost + 8,  // 48 overrun (fuel cut) timer
  steer_pos,         // 49
  steer_vel,         // 50
  lsd_cap,           // 51 LSD ramp torque that sets the capacity (stick_slip with a capacity lag; else unused)
  N
};
}  // namespace sx

/// Simulator record names of the state vector (Flagship.step_snapshot keys).
inline std::array<std::string, sx::N> state_names()
{
  const std::string v = "state/vehicle_dynamics/", d = "state/drivetrain/", s = "state/steering_actuator/";
  std::array<std::string, sx::N> n;
  const char * base[12] = {"x_m", "y_m", "z_m", "psi_rad", "phi_rad", "theta_rad", "v_x_mps", "v_y_mps", "v_z_mps",
                           "psi_dot_radps", "phi_dot_radps", "theta_dot_radps"};
  for (int i = 0; i < 12; ++i) n[i] = v + base[i];
  const char * w[4] = {"FL", "FR", "RL", "RR"};
  for (int i = 0; i < 4; ++i) {
    n[sx::zw + i] = v + "z_w_" + w[i] + "_m", n[sx::vzw + i] = v + "v_z_w_" + w[i] + "_mps";
    n[sx::kap + i] = v + "kappa_tire_" + w[i], n[sx::alp + i] = v + "alpha_tire_" + w[i];
    n[sx::cap + i] = v + "contact_capacity_" + w[i] + "_N";
  }
  const char * dts[17] = {"omega_FL_radps", "omega_FR_radps", "omega_rear_axle_radps", "omega_diff_rear_radps",
                          "omega_engine_decoupled_radps", "M_engine_Nm", "i_current", "i_current_rate",
                          "boost_spool_1_kPa", "boost_spool_kPa", "boost_wastegate_integral_kPa", "boost_core_kPa",
                          "boost_deficit_kPa", "boost_air_demand_filtered", "shift_cut_hold_up",
                          "shift_cut_hold_down", "overrun_timer_s"};
  for (int i = 0; i < 17; ++i) n[sx::w_fl + i] = d + dts[i];
  n[sx::steer_pos] = s + "position_rad", n[sx::steer_vel] = s + "velocity_radps";
  n[sx::lsd_cap] = d + "LSD_capacity_input_torque_Nm";
  return n;
}

/// Branches of the model's switches decided outside the model (optimisation models: a mode schedule along the
/// path, kept consistent with the guards by an outer loop). < 0: the model's own switch (smooth or exact), else the
/// branch, which makes the equations smooth across the switch.
struct Modes
{
  int fuel_cut{-1};   // 0 firing, 1 overrun fuel cut; with a given branch the overrun timer stands still
  int spool{-1};      // 0 falling, 1 rising spool time constant
  int integral{-1};   // wastegate integral: 0 integrating, 1 held at its upper bound, 2 at its lower bound
  int wastegate{-1};  // wastegate position: 0 between its bounds, 1 at the capacity limit, 2 at zero
  int lsd{-1};        // limited-slip locking ratio: 0 coast, 1 drive (stick_slip: of the capacity input torque)
  int steer{-1};      // 0: steering actuator inside its rate and angle limits (the limits as bounds outside)
  bool bounded{false};  // inputs within their ranges by bounds outside: no clamps of throttle and pressures
  std::array<int, 4> memory{-1, -1, -1, -1};    // tire load memory: 0 release, 1 build
  std::array<int, 4> recovery{-1, -1, -1, -1};  // longitudinal relaxation recovery: 0 off, 1 on
  std::array<int, 4> damper{-1, -1, -1, -1};    // damper direction: 0 bump, 1 rebound curve
};

/// Arguments of the switches (Eval::guard): the branch a switch takes follows from their signs.
namespace gx
{
enum : int {
  lift,        // fuel-cut throttle threshold - throttle [%] (> 0: lifted)
  rpm,         // engine speed - fuel-cut minimum speed [rpm]
  timer,       // overrun timer - fuel-cut delay [s]
  spool,       // spool target - spool state [kPa] (> 0: rising)
  int_hi,      // wastegate integral - its upper bound [kPa]
  int_lo,      // lower bound - wastegate integral [kPa]
  drive,       // the integral's drive (gain x boost error)
  wg_raw,      // wastegate position before its clamp
  wg_limit,    // its upper bound (capacity)
  lsd,         // transmitted torque [Nm] (> 0: drive); stick_slip: the torque that sets the capacity
  mem,         // 10..13 tire load - load memory [N] (> 0: build)
  rec_kap = mem + 4,   // 14..17 relaxed longitudinal slip
  rec_star = rec_kap + 4,  // 18..21 raw - relaxed longitudinal slip
  damper = rec_star + 4,   // 22..25 damper velocity (> 0: rebound)
  N = damper + 4
};
}  // namespace gx

/// Inputs as the flagship harness applies them (brake pressures directly, no servo / communication delays).
template <class T>
struct Input
{
  T steer{0.0};            // requested steering angle [rad]
  T throttle{0.0};         // [0, 1]
  std::array<T, 4> p{};    // brake pressures [Pa]
  int gear_desired{1};
  int gear_request{0};     // >= 1: shift request, else gear_desired
  double t_up{10.0}, t_down{10.0};  // time since the last up- / downshift request [s] (ECU shift cut)
  bool push_to_pass{false};
  // Prescribed shift (optimisation models; off while ratio_target is NaN): the gearbox ratio target and the shift's
  // cuts as given weights in [0, 1] instead of the gear request logic and its state-triggered switches. ratio_cut
  // zeroes the engine torque (the cut while the ratio is off target), ecu_cut blends it to the drag torque (the ECU
  // shift cut), boost_cut is the turbo's shift cut depth; the cut-hold states stand still.
  double ratio_target{std::numeric_limits<double>::quiet_NaN()};
  T ratio_cut{0.0}, ecu_cut{0.0}, boost_cut{0.0};
  Modes modes{};
};

template <class T>
struct Eval
{
  std::array<T, sx::N> dx{};
  std::array<T, 4> Fz{}, Fx{}, Fy{}, Mx{}, Mz{}, kappa_star{}, alpha_star{}, R_eff{}, res{};
  std::array<T, 4> delta{}, gamma{};  // effective steer angle and tire camber per wheel
  T ax{0.0}, ay{0.0}, omega_engine{0.0}, boost_kPa{0.0}, engine_torque{0.0};
  T lsd_torque{0.0}, lsd_limit{0.0}, lsd_input{0.0};  // LSD torque per wheel (opposes w_df), its limit, ramp input
  T slip_excess{0.0};  // optimisation tire (Params::SlipPeaks): sum of the squared raw slip excesses
  int gear{1};
  std::array<double, gx::N> guard{};  // switch arguments (values), see gx
};

namespace detail
{
inline double lift(double, double g, double, double) { return g; }
template <int N>
inline Dual1<N> lift(const Dual1<N> & v, double g, double d1, double) { return chain1(v, g, d1); }
template <int N>
inline Dual2<N> lift(const Dual2<N> & v, double g, double d1, double d2) { return point_mass::chain(v, g, d1, d2); }

/// Smooth or exact switch between a (x > 0) and b.
template <class T>
inline T select(const T & x, const T & a, const T & b, const Kinks & k, double scale)
{
  using std::tanh;
  if (k.smooth) {
    const T s = 0.5 * (1.0 + tanh(x / (k.eps * scale)));
    return b + s * (a - b);
  }
  return value(x) > 0.0 ? a : b;
}

/// Optimisation tire: peak slip of coefficient set c at load F [N] (cubic in kN).
template <class T>
inline T peak_at(const std::array<double, 4> & c, const T & F)
{
  const T f = F / 1000.0;
  return c[0] + f * (c[1] + f * (c[2] + f * c[3]));
}

/// The positive / negative peak blended smoothly across x = 0.
template <class T>
inline T peak_of(const std::array<double, 4> & pos, const std::array<double, 4> & neg, const T & x, const T & F)
{
  using std::tanh;
  const T w = 0.5 * (1.0 + tanh(x / 0.002));
  return peak_at(neg, F) + w * (peak_at(pos, F) - peak_at(neg, F));
}

/// x almost unchanged on [-pk, pk], approaching +-pk beyond it: x / (1 + (x / pk)^order)^(1 / order).
template <class T>
inline T saturate(const T & x, const T & pk, int order)
{
  using std::pow;
  const T a2 = (x / pk) * (x / pk);
  T an = a2;
  for (int i = 2; i < order; i += 2) an = an * a2;
  return x / pow(T(1.0 + an), 1.0 / order);
}

/// drivetrain lookup::interp1 / interp2 (clamped knots, linear / bilinear).
inline std::pair<std::size_t, double> locate(const std::vector<double> & knots, double x)
{
  if (x <= knots.front()) return {0, 0.0};
  if (x >= knots.back()) return {knots.size() - 2, 1.0};
  const std::size_t i = static_cast<std::size_t>(std::upper_bound(knots.begin(), knots.end(), x) - knots.begin()) - 1;
  return {i, (x - knots[i]) / (knots[i + 1] - knots[i])};
}
template <class T>
inline T locate_w(const std::vector<double> & knots, const T & x, std::size_t & i)
{
  const double xv = value(x);
  if (xv <= knots.front()) return i = 0, T(0.0);
  if (xv >= knots.back()) return i = knots.size() - 2, T(1.0);
  i = static_cast<std::size_t>(std::upper_bound(knots.begin(), knots.end(), xv) - knots.begin()) - 1;
  return (x - knots[i]) / (knots[i + 1] - knots[i]);
}
template <class T>
inline T interp1(const std::vector<double> & knots, const std::vector<double> & values, const T & x)
{
  std::size_t i;
  const T w = locate_w(knots, x, i);
  return values[i] + w * (values[i + 1] - values[i]);
}
template <class T>
inline T interp2(const std::vector<double> & xk, const std::vector<double> & yk, const std::vector<double> & v,
                 const T & x, const T & y)
{
  std::size_t i, j;
  const T wx = locate_w(xk, x, i), wy = locate_w(yk, y, j);
  const std::size_t ny = yk.size();
  const double v00 = v[i * ny + j], v01 = v[i * ny + j + 1], v10 = v[(i + 1) * ny + j], v11 = v[(i + 1) * ny + j + 1];
  return (1.0 - wx) * ((1.0 - wy) * v00 + wy * v01) + wx * ((1.0 - wy) * v10 + wy * v11);
}

/// GenericRadialLookup::stiffness with the speed and the load in T (the pressure is a parameter).
template <class T>
inline T radial_stiffness(const Params & p, bool rear, const T & speed, double gauge, const T & load, const Kinks & k)
{
  const auto & a = rear ? p.radial_rear : p.radial_front;
  const int ip = radial_interval(p.radial_pressures, gauge), n = radial_interval(p.radial_loads, value(load));
  const double wp = (gauge - p.radial_pressures[ip]) / (p.radial_pressures[ip + 1] - p.radial_pressures[ip]);
  const T wn = (load - p.radial_loads[n]) / (p.radial_loads[n + 1] - p.radial_loads[n]);
  std::array<T, 3> y{};
  std::array<double, 3> yv{};
  for (int v = 0; v < 3; ++v) {
    auto at = [&](int pi, int fi) { return a[(v * 4 + pi) * 8 + fi]; };
    const T low = at(ip, n) + wn * (at(ip, n + 1) - at(ip, n));
    const T high = at(ip + 1, n) + wn * (at(ip + 1, n + 1) - at(ip + 1, n));
    y[v] = low + wp * (high - low), yv[v] = value(y[v]);
  }
  // the simulator's tangents (harmonic mean, endpoint rule) are functions of the knot values: in T as well
  const auto & s = p.radial_speeds;
  const double h = s[1] - s[0];
  const T sa = (y[1] - y[0]) / h, sb = (y[2] - y[1]) / h;
  auto endpoint = [&](const T & ea, const T & eb) -> T {
    const T d = (3.0 * ea - eb) / 2.0;
    if (value(d) * value(ea) <= 0.0) return T(0.0);
    if (value(ea) * value(eb) < 0.0 && std::abs(value(d)) > 3.0 * std::abs(value(ea))) return 3.0 * ea;
    return d;
  };
  const T d0 = endpoint(sa, sb), d2 = endpoint(sb, sa);
  const T d1 = value(sa) * value(sb) <= 0.0 ? T(0.0) : T(2.0 * sa * sb / (sa + sb));
  const T xs = vabs(speed, k, 1.0);
  const double xv = value(xs);
  if (xv <= s[0]) return y[0] + d0 * (xs - s[0]);
  if (xv >= s[2]) return y[2] + d2 * (xs - s[2]);
  const int j = xv < s[1] ? 0 : 1;
  const T t = (xs - s[j]) / h, t2 = t * t, t3 = t2 * t;
  const T dj = j == 0 ? d0 : d1, dj1 = j == 0 ? d1 : d2;
  return (2.0 * t3 - 3.0 * t2 + 1.0) * y[j] + (t3 - 2.0 * t2 + t) * h * dj + (-2.0 * t3 + 3.0 * t2) * y[j + 1] +
         (t3 - t2) * h * dj1;
}

static constexpr double kGx[8] = {-.9602898564975363, -.7966664774136267, -.5255324099163290, -.1834346424956498,
                                  .1834346424956498,  .5255324099163290,  .7966664774136267,  .9602898564975363};
static constexpr double kGw[8] = {.1012285362903763, .2223810344533745, .3137066458778873, .3626837833783620,
                                  .3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763};

/// GenericRadialCompliance::integral: int_a^b 1 / K(f) df (two 8-point Gauss-Legendre panels).
template <class T, class A>
inline T compliance_integral(const Params & p, bool rear, const T & speed, double gauge, const A & a, const A & b,
                             const Kinks & k)
{
  const A width = (b - a) / 2.0, half = width / 2.0;
  T v(0.0);
  for (int panel = 0; panel < 2; ++panel)
    for (int i = 0; i < 8; ++i) {
      const A f = a + (panel + 0.5) * width + half * kGx[i];
      v += (half * kGw[i]) / radial_stiffness(p, rear, speed, gauge, T(f), k);
    }
  return v;
}

/// mf62_free_radius / mf62_vertical_force / mf62_effective_radius in T.
template <class T>
inline T free_radius(const Mf62Vertical & t, const T & omega)
{
  return t.UNLOADED_RADIUS * (t.Q_RE0 + t.Q_V1 * (omega * t.UNLOADED_RADIUS / t.LONGVL) * (omega * t.UNLOADED_RADIUS / t.LONGVL));
}
template <class T>
inline T vertical_force(const Mf62Vertical & t, double gauge, const T & omega, const T & gamma, const T & loaded,
                        const T & fy, const Kinks & k)
{
  using std::pow;
  using std::sqrt;
  using std::tan;
  const double R = t.UNLOADED_RADIUS, F0 = t.FNOMIN;
  const T fr = free_radius(t, omega);
  const T r = vmax(loaded, T(t.RIM_RADIUS * .5), k, 1e-3);
  const double q1 = std::sqrt(std::max(0., std::pow(t.VERTICAL_STIFFNESS * R / F0, 2) - 4. * t.Q_FZ2));
  const T sf = (t.Q_FYS1 + t.Q_FYS2 * r / fr + t.Q_FYS3 * (r / fr) * (r / fr)) * gamma;
  const T camden = t.Q_CAM1 * fr + t.Q_CAM2 * fr * fr;
  const T ratio = std::abs(value(camden)) > 1e-12 ? T((t.Q_CAM1 * r + t.Q_CAM2 * r * r) / camden) : T(0.0);
  const T rhof = fr - r;
  T camber(0.0);
  if (!(std::abs(value(gamma)) < 1e-12 && !k.smooth))
    camber = ratio * ratio * ((1.075 - .5 * t.ASPECT_RATIO) * t.WIDTH / 8.) * vabs(T(tan(gamma)), k, 1e-4) -
             t.Q_CAM3 * vmax(rhof, T(0.0), k, 1e-4) * vabs(gamma, k, 1e-4);
  const T rho = vmax(T(rhof + camber), T(0.0), k, 1e-5);
  if (value(rho) == 0.0) return T(0.0);
  const T lateral = pow(T(vmax(T(rho / R), T(1e-12), k, 1e-6)), t.Q_FCY2) * t.Q_FCY * (fy - sf) / F0;
  const T corr = vmax(T(1. + t.Q_V2 * (R / t.LONGVL) * vabs(omega, k, 1e-2) - lateral * lateral), T(0.0), k, 1e-4) *
                 (1. + t.PFZ1 * (gauge - t.NOMPRES) / t.NOMPRES);
  const T force = vmax(T(corr * (q1 * rho / R + t.Q_FZ2 * (rho / R) * (rho / R)) * F0), T(0.0), k, 1.0);
  return vmax(force, T(t.BOTTOM_STIFF * vmax(T(t.RIM_RADIUS + t.BOTTOM_OFFST - r), T(0.0), k, 1e-5)), k, 1.0);
}
template <class T>
inline T effective_radius(const Mf62Vertical & t, const T & force, double gauge, const T & omega)
{
  using std::atan;
  const double cz = t.VERTICAL_STIFFNESS * (1. + t.PFZ1 * (gauge - t.NOMPRES) / t.NOMPRES);
  return free_radius(t, omega) - (t.FNOMIN / cz) * (t.DREFF * atan(t.BREFF * force / t.FNOMIN) + t.FREFF * force / t.FNOMIN);
}
/// manufacturer_fy_factor (enforce_domain off: the simulator's robust path).
template <class T>
inline T fy_factor(const Mf62Vertical & t, double gauge, const T & speed, const T & gamma, const T & rho, const T & fy,
                   const T & normal, const Kinks & k)
{
  if (value(normal) < 1e-8) return T(1.0);
  const T omega = vabs(speed, k, 1e-2) / t.UNLOADED_RADIUS;
  const T loaded = free_radius(t, omega) - vmax(rho, T(1e-8), k, 1e-8);
  const T base = vertical_force(t, gauge, omega, gamma, loaded, T(0.0), k);
  const T changed = vertical_force(t, gauge, omega, gamma, loaded, fy, k);
  if (value(base) <= 1e-8) return T(1.0);
  return 1. + vmin(T(1.0), T(normal / 100.), k, 1e-2) * (changed / base - 1.);
}
}  // namespace detail

/// Per-evaluation quantities that do not depend on the tire loads (steering, kinematics, wheel velocities, the
/// speed-dependent compliance of the full radial panels per axle).
template <class T>
struct Prep
{
  T steer_angle, steer_rate, steer_acc, steer_dpos, rack_rate, speed;
  std::array<T, 4> omega, delta, tire_gamma, q, q_vel, spring_m, spring_jac, arb_m, arb_jac, geom_ext, leverage,
    damper_steer_jac, contact_x, contact_y, jac_x, jac_y, jac_z, angjac_x, angjac_y, angjac_z, Vtx, Vty, d;
  std::array<std::array<T, 9>, 2> rho_full;
  Modes modes;  // the input's switch branches (the contact's load memory)
};
#define FAD_PREP_SCALARS(X) X(steer_angle) X(steer_rate) X(steer_acc) X(steer_dpos) X(rack_rate) X(speed)
#define FAD_PREP_ARRAYS(X)                                                                                       \
  X(omega) X(delta) X(tire_gamma) X(q) X(q_vel) X(spring_m) X(spring_jac) X(arb_m) X(arb_jac) X(geom_ext)       \
  X(leverage) X(damper_steer_jac) X(contact_x) X(contact_y) X(jac_x) X(jac_y) X(jac_z) X(angjac_x) X(angjac_y)   \
  X(angjac_z) X(Vtx) X(Vty) X(d)
/// Value copy of a preparation in another scalar type (constants there).
template <class U, class T>
Prep<U> convert(const Prep<T> & a)
{
  Prep<U> b;
#define FAD_S(n) b.n = U(value(a.n));
#define FAD_A(n) for (int i = 0; i < 4; ++i) b.n[i] = U(value(a.n[i]));
  FAD_PREP_SCALARS(FAD_S)
  FAD_PREP_ARRAYS(FAD_A)
#undef FAD_S
#undef FAD_A
  for (int ax = 0; ax < 2; ++ax)
    for (int j = 0; j < 9; ++j) b.rho_full[ax][j] = U(value(a.rho_full[ax][j]));
  b.modes = a.modes;
  return b;
}
#undef FAD_PREP_SCALARS
#undef FAD_PREP_ARRAYS

template <class T>
class Model
{
public:
  using Pre = Prep<T>;
  explicit Model(const Params & p, Kinks k = {}) : p_(p), k_(k) {}
  const Params & params() const { return p_; }
  const Kinks & kinks() const { return k_; }

  /// Everything at state x, inputs u and tire loads Fz: out.dx and the radial residuals out.res [m].
  void evaluate(const T * x, const Input<T> & u, const std::array<T, 4> & Fz, Eval<T> & out) const
  {
    Pre pre;
    prepare(x, u, pre);
    assemble(x, u, pre, Fz, out);
  }

  /// Tire loads of state x (the radial law's root per wheel; Newton from guess, values only); slope: dres / dFz.
  std::array<double, 4> solve_loads(const Prep<double> & pre, const double * x, std::array<double, 4> guess,
                                    std::array<double, 4> * slope = nullptr) const;

  /// Derivatives with the loads solved (guess: warm start, updated). For T != double the loads carry their
  /// first derivatives (implicit function theorem: one Newton step in T at the root).
  void xdot(const T * x, const Input<T> & u, Eval<T> & out, std::array<double, 4> * guess = nullptr) const;

  void prepare(const T * x, const Input<T> & u, Pre & s) const;

  void assemble(const T * x, const Input<T> & u, const Pre & pre, const std::array<T, 4> & Fz, Eval<T> & out) const
  {
    for (int i = 0; i < 4; ++i) {
      const Contact c = contact(x, pre, i, Fz[i]);
      out.Fz[i] = Fz[i], out.Fx[i] = c.Fx, out.Fy[i] = c.Fy, out.Mx[i] = c.Mx, out.Mz[i] = c.Mz;
      out.kappa_star[i] = c.kappa_star, out.alpha_star[i] = c.alpha_star, out.R_eff[i] = c.R_eff;
      out.res[i] = c.res, out.delta[i] = pre.delta[i], out.gamma[i] = pre.tire_gamma[i];
    }
    finish(x, u, pre, out);
  }

private:
  const Params & p_;
  Kinks k_;
  static constexpr double G = 9.81;

  struct Contact
  {
    T Fx, Fy, Mx, Mz, kappa_star, alpha_star, R_eff, res, rho;
  };

  // ------------------------------------------------------------------------------------------------- steering,
  // suspension kinematics, wheel velocities and the speed-dependent part of the radial compliance
  void prepare_impl(const T * x, const Input<T> & u, Pre & s) const
  {
    using std::atan2;
    using std::cos;
    using std::sin;
    const Kinks & k = k_;
    s.modes = u.modes;
    // PT1SteeringActuatorModel, damped PT2 branch
    if (u.modes.steer == 0) {
      // inside the rate and angle limits (kept by bounds outside): the PT2 itself
      const T pos = x[sx::steer_pos], vel = x[sx::steer_vel];
      s.steer_acc = p_.steer_omega * p_.steer_omega * (u.steer - pos) - 2.0 * p_.steer_damping * p_.steer_omega * vel;
      s.steer_dpos = vel;
      s.steer_angle = pos + p_.steer_offset, s.steer_rate = vel;
    } else {
      const double rise = p_.steer_rate_rise, fall = p_.steer_rate_fall, amax = p_.steer_angle_max, w = p_.steer_omega;
      const T pos = x[sx::steer_pos];
      const T vel = vclamp(x[sx::steer_vel], -fall, rise, k, 1e-2);
      T acc = w * w * (u.steer - pos) - 2.0 * p_.steer_damping * w * vel;
      const double velv = value(vel), accv = value(acc), posv = value(pos);
      if ((velv >= rise && accv > 0.0) || (velv <= -fall && accv < 0.0) || (posv >= amax && accv > 0.0) ||
          (posv <= -amax && accv < 0.0))
        acc = T(0.0);
      T dpos = vclamp(vel, -fall, rise, k, 1e-2);
      if (posv <= -amax) dpos = vmax(T(0.0), dpos, k, 1e-2);
      if (posv >= amax) dpos = vmin(T(0.0), dpos, k, 1e-2);
      s.steer_acc = acc, s.steer_dpos = dpos;
      s.steer_angle = pos + p_.steer_offset, s.steer_rate = dpos;
    }
    s.omega = {x[sx::w_fl], x[sx::w_fr], T(x[sx::w_ax] + x[sx::w_df]), T(x[sx::w_ax] - x[sx::w_df])};
    // calculate_effective_steering_angle (kinematics branch); both front wheels at the actuator angle
    const T mean = s.steer_angle;
    const auto rack = suspension_lookup(mean, p_.kinematic_mean_angle, p_.kinematic_rack);
    s.rack_rate = rack.second * s.steer_rate;
    const T &th = x[sx::theta], &ph = x[sx::phi];
    for (int i = 0; i < 4; ++i) {
      const double side = i % 2 ? -1. : 1.;
      const double xx = i < 2 ? p_.l_f_sprung : -p_.l_r_sprung, yy = side * (i < 2 ? p_.b_f : p_.b_r) / 2. - p_.body_cg_y;
      const T attachment = x[sx::z] + ph * yy - th * xx;
      const T q = x[sx::zw + i] - attachment;
      const T control = i < 2 ? T(-side * rack.first) : T(0.0);
      const KinematicTable & t = i < 2 ? p_.kin_front : p_.kin_rear;
      auto lookup = [&](const std::vector<double> & f) { return suspension_map(q, control, p_.kinematic_travel, t.control, f); };
      const auto spring = lookup(t.spring), damper = lookup(t.damper), arb = lookup(t.arb);
      s.arb_m[i] = arb.value, s.arb_jac[i] = arb.dq, s.q[i] = q;
      s.q_vel[i] = x[sx::vzw + i] - x[sx::vz] - x[sx::phid] * yy + x[sx::thetad] * xx;
      s.spring_m[i] = spring.value, s.spring_jac[i] = spring.dq;
      s.geom_ext[i] = -damper.value, s.leverage[i] = damper.dq, s.damper_steer_jac[i] = damper.ds;
      Vec3<T> n{lookup(t.normal_x).value, lookup(t.normal_y).value, lookup(t.normal_z).value};
      Vec3<T> cp{lookup(t.contact_x).value, lookup(t.contact_y).value, lookup(t.contact_z).value};
      Vec3<T> j{lookup(t.jac_x).value, lookup(t.jac_y).value, lookup(t.jac_z).value};
      Vec3<T> w{lookup(t.angjac_x).value, lookup(t.angjac_y).value, lookup(t.angjac_z).value};
      if (i % 2 == 0) {
        n.x = -n.x, n.z = -n.z, cp.y = -cp.y, j.y = -j.y, w.x = -w.x, w.z = -w.z;
      }
      n = normalized(rot_body(th, ph, rot_z(side * p_.toe_out[i], normalized(n))));
      s.delta[i] = atan2(T(-n.x), n.y);
      using std::asin;
      using flagship_ad::asin;  // Dual2 (point_mass) has none of its own
      const T gamma = -side * asin(vclamp(n.z, -1., 1., k, 1e-6));
      s.tire_gamma[i] = -gamma;
      j = rot_body(th, ph, j), w = rot_body(th, ph, w), cp = rot_body(th, ph, cp);
      s.contact_x[i] = cp.x, s.contact_y[i] = cp.y;
      s.jac_x[i] = j.x, s.jac_y[i] = j.y, s.jac_z[i] = j.z;
      s.angjac_x[i] = w.x, s.angjac_y[i] = w.y, s.angjac_z[i] = w.z;
      // wheel over ground (material velocity branch), tire frame
      const T h = p_.h_cg + x[sx::z];
      const double xplan = i < 2 ? p_.l_f : -p_.l_r;
      const T vxw = x[sx::vx] - (cp.y - p_.vehicle_cg_y) * x[sx::r] - h * x[sx::thetad] + j.x * s.q_vel[i];
      const T vyw = x[sx::vy] + (xplan + cp.x) * x[sx::r] + h * x[sx::phid] + j.y * s.q_vel[i];
      const T c = cos(s.delta[i]), sn = sin(s.delta[i]);
      s.Vtx[i] = c * vxw + sn * vyw, s.Vty[i] = -sn * vxw + c * vyw;
      s.d[i] = p_.radial_nominal_compression[i] - x[sx::zw + i];
    }
    // radial compliance at the vehicle speed: full panels from the precomputed nodes, the speed basis once per
    // evaluation (in Dual2<1> on the speed and lifted, so its cost does not grow with the derivative count)
    using std::sqrt;
    s.speed = sqrt(x[sx::vx] * x[sx::vx] + x[sx::vy] * x[sx::vy]);
    auto panels = [&](auto sp_v) {
      using S = decltype(sp_v);
      const auto & sp = p_.radial_speeds;
      const double hh = sp[1] - sp[0];
      const S xs = vabs(sp_v, k, 1.0);
      const double xv = value(xs);
      std::array<S, 3> cy{S(0.0), S(0.0), S(0.0)}, cd{S(0.0), S(0.0), S(0.0)};
      if (xv <= sp[0]) {
        cy[0] = S(1.0), cd[0] = xs - sp[0];
      } else if (xv >= sp[2]) {
        cy[2] = S(1.0), cd[2] = xs - sp[2];
      } else {
        const int j = xv < sp[1] ? 0 : 1;
        const S t = (xs - sp[j]) / hh, t2 = t * t, t3 = t2 * t;
        cy[j] = 2.0 * t3 - 3.0 * t2 + 1.0, cd[j] = (t3 - 2.0 * t2 + t) * hh;
        cy[j + 1] = -2.0 * t3 + 3.0 * t2, cd[j + 1] = (t3 - t2) * hh;
      }
      std::array<std::array<S, 9>, 2> rf;
      for (int axle = 0; axle < 2; ++axle) {
        S acc(0.0);
        rf[axle][0] = S(0.0);
        for (int panel = 0; panel < 8; ++panel) {
          for (int q = 0; q < 16; ++q) {
            const auto & nd = p_.radial_nodes[axle][panel * 16 + q];
            acc += nd.w / (cy[0] * nd.y[0] + cy[1] * nd.y[1] + cy[2] * nd.y[2] + cd[0] * nd.d[0] + cd[1] * nd.d[1] +
                           cd[2] * nd.d[2]);
          }
          rf[axle][panel + 1] = acc;
        }
      }
      return rf;
    };
    if constexpr (std::is_same_v<T, double>) {
      s.rho_full = panels(s.speed);
    } else {
      const auto rf = panels(Dual2<1>::variable(value(s.speed), 0));
      for (int axle = 0; axle < 2; ++axle)
        for (int j = 0; j < 9; ++j) s.rho_full[axle][j] = detail::lift(s.speed, rf[axle][j].v, rf[axle][j].g[0], rf[axle][j].h[0]);
    }
  }

  /// Compliance rho(F) of wheel i at the prepared speed.
  T compliance(const Pre & s, int i, const T & F) const
  {
    const double gauge = p_.inflation[i] - p_.atmosphere;
    const int j = std::min(8, static_cast<int>(value(F) / 1000.));
    return s.rho_full[i >= 2][j] + detail::compliance_integral<T, T>(p_, i >= 2, s.speed, gauge, T(1000. * j), F, k_);
  }

  // ---------------------------------------------------------------------------------- one wheel at load F
  Contact contact(const T * x, const Pre & s, int i, const T & F) const
  {
    using std::atan2;
    const Kinks & k = k_;
    const Mf62Vertical & vt = i < 2 ? p_.vertical_front : p_.vertical_rear;
    const double gauge = p_.inflation[i] - p_.atmosphere;
    Contact c;
    c.R_eff = detail::effective_radius(vt, F, gauge, s.omega[i]);
    const T vrot = c.R_eff * s.omega[i];
    c.kappa_star = vclamp(T((vrot - s.Vtx[i]) / vmax(T(3.0), s.Vtx[i], k, 1e-2)), -1., 1., k, 1e-3);
    c.alpha_star = -atan2(s.Vty[i], vmax(T(1.0), s.Vtx[i], k, 1e-2));
    const double mirror = i % 2 ? -1.0 : 1.0;
    if (value(F) <= 0.0) {
      c.Fx = c.Fy = c.Mx = c.Mz = T(0.0);
    } else {
      const T load = vmax(F, T(p_.low_load_boundary), k, 1.0);
      T a_arg = mirror * x[sx::alp + i], k_arg = x[sx::kap + i];
      if (p_.slip_peaks.enabled) {
        const auto & c = p_.slip_peaks.coef[i];
        const int n = p_.slip_peaks.order;
        k_arg = detail::saturate(k_arg, detail::peak_of(c[0], c[1], k_arg, load), n);
        a_arg = detail::saturate(a_arg, detail::peak_of(c[2], c[3], a_arg, load), n);
      }
      const TireOut<T> o = mf62(p_.tire[i], load, a_arg, k_arg, s.tire_gamma[i], gauge, k);
      const T low = F / load;
      // the memory's share: capacity / load, clamped to [0, 1] (build: load above the capacity, release: below)
      const int mm = s.modes.memory[i];
      const T share = mm == 0 ? T(1.0) : (mm == 1 ? T(x[sx::cap + i] / F) : vclamp(T(x[sx::cap + i] / F), 0., 1., k, 1e-3));
      const T mem = 1. - p_.load_memory_fraction + p_.load_memory_fraction * share;
      c.Fx = o.Fx * low * mem, c.Fy = mirror * o.Fy * low * mem;
      c.Mx = mirror * o.Mx * low, c.Mz = mirror * o.Mz * low * mem;
    }
    // radial law: rho(F) = soften(Fx) fy_factor(Fy, rho, F) d
    c.rho = compliance(s, i, F);
    const double ref = i < 2 ? p_.radial_force_reference_f : p_.radial_force_reference_r;
    const T fx_factor = 1. - p_.radial_softening_fraction * (c.Fx / ref) * (c.Fx / ref);
    const T fy_factor = detail::fy_factor(vt, gauge, s.speed, s.tire_gamma[i], c.rho, T(c.Fy * mirror), F, k);
    // (a lifted wheel, d <= 0: rho(F) = 0, F = 0; the simulator's force floor of 1 mN aside)
    c.res = c.rho - fx_factor * fy_factor * vmax(s.d[i], T(0.0), k, 1e-6);
    return c;
  }

  // ----------------------------------------------------------- suspension, aero, body, tires, drivetrain
  void finish(const T * x, const Input<T> & u, const Pre & s, Eval<T> & out) const
  {
    using std::cos;
    using std::sin;
    using std::tanh;
    const Kinks & k = k_;
    std::array<T, 4> Fbx, Fby, susp;
    for (int i = 0; i < 4; ++i) {
      const T c = cos(s.delta[i]), sn = sin(s.delta[i]);
      Fbx[i] = c * out.Fx[i] - sn * out.Fy[i], Fby[i] = sn * out.Fx[i] + c * out.Fy[i];
    }
    // spring, bump stop + end stop, damper, ARB, axle (kinematic jacobians)
    std::array<T, 4> spring, bump, damper, arb, heave, axle, comp_speed;
    for (int i = 0; i < 4; ++i) {
      const double kk = i < 2 ? p_.c_f : p_.c_r;
      const T preload = T(p_.spring_initial_compression[i] / p_.spring_j0[i < 2 ? 0 : 1]);
      spring[i] = -kk * (s.spring_m[i] + preload) * s.spring_jac[i];
      const T rate = i < 2 ? T((i % 2 ? 1. : -1.) * s.rack_rate) : T(0.0);
      comp_speed[i] = -s.q_vel[i] - s.damper_steer_jac[i] * rate / s.leverage[i];
      const double gap = i < 2 ? p_.bump_gap_f : p_.bump_gap_r;
      const T actual = vmax(T(0.0), T(-s.geom_ext[i] - gap), k, 1e-5);
      bump[i] = -(i < 2 ? p_.bump_stiffness_f : p_.bump_stiffness_r) * actual * actual * s.leverage[i];
      const double ratio = i < 2 ? p_.damper_motion_ratio_f : p_.damper_motion_ratio_r;
      const double bt = i < 2 ? p_.stroke_bump_front : p_.stroke_bump_rear;
      const double rb = i < 2 ? p_.stroke_rebound_front : p_.stroke_rebound_rear;
      const T qe = s.geom_ext[i] / ratio, ve = comp_speed[i] * s.leverage[i] / ratio;
      const T dx = vmax(T(0.0), T(qe - rb), k, 1e-5) - vmax(T(0.0), T(-qe - bt), k, 1e-5);
      T force = p_.endstop_stiffness * dx;
      if (k.smooth) {
        // damping engaged beyond the stops while moving outwards
        const T out_r = detail::select(T(qe - rb), T(1.0), T(0.0), k, 1e-5) * detail::select(ve, T(1.0), T(0.0), k, 1e-2);
        const T out_b = detail::select(T(-qe - bt), T(1.0), T(0.0), k, 1e-5) * detail::select(T(-ve), T(1.0), T(0.0), k, 1e-2);
        force += p_.endstop_damping * ve * (out_r + out_b);
      } else if ((value(qe) > rb && value(ve) > 0.) || (value(qe) < -bt && value(ve) < 0.)) {
        force += p_.endstop_damping * ve;
      }
      bump[i] += force * s.leverage[i] / ratio;
      // damper curve
      const T velocity = comp_speed[i] * s.leverage[i];
      const auto & sp = p_.damper_speed;
      auto curve = [&](const std::vector<double> & f, const T & shaft) -> T {
        const double sv = value(shaft);
        const std::size_t hi = std::clamp<std::size_t>(std::upper_bound(sp.begin(), sp.end(), sv) - sp.begin(), 1, sp.size() - 1);
        return f[hi - 1] + (shaft - sp[hi - 1]) * (f[hi] - f[hi - 1]) / (sp[hi] - sp[hi - 1]);
      };
      const auto & reb = i < 2 ? p_.damper_rebound_f : p_.damper_rebound_r;
      const auto & bmp = i < 2 ? p_.damper_bump_f : p_.damper_bump_r;
      const T shaft = vabs(velocity, k, 1e-3) / ratio;
      out.guard[gx::damper + i] = value(velocity);
      const int dm = u.modes.damper[i];
      if (dm >= 0) {
        // the direction given: one curve at the signed shaft speed (no blend across zero velocity)
        const T fv = curve(dm == 1 ? reb : bmp, T((dm == 1 ? velocity : T(-velocity)) / ratio));
        damper[i] = (dm == 1 ? fv : T(-fv)) * s.leverage[i] / ratio;
      } else if (k.smooth) {
        const T fr = curve(reb, shaft), fb = curve(bmp, shaft);
        damper[i] = (detail::select(velocity, fr, fb, k, 1e-3)) * s.leverage[i] / ratio * sgn(velocity, k, 1e-3);
      } else {
        const T value_ = curve(value(velocity) >= 0. ? reb : bmp, shaft);
        damper[i] = value(velocity) >= 0. ? T(value_ * s.leverage[i] / ratio) : T(-value_ * s.leverage[i] / ratio);
      }
      axle[i] = Fbx[i] * s.jac_x[i] + Fby[i] * s.jac_y[i] + out.Fz[i] * (s.jac_z[i] - 1.) +
                out.Mx[i] * (cos(s.delta[i]) * s.angjac_x[i] + sin(s.delta[i]) * s.angjac_y[i]) + out.Mz[i] * s.angjac_z[i];
    }
    for (int ax = 0; ax < 2; ++ax) {
      const int l = 2 * ax, r = l + 1;
      const double K = ax == 0 ? p_.c_ar_f : p_.c_ar_r;
      const T twist = s.arb_m[l] - s.arb_m[r];
      arb[l] = -.5 * K * twist * s.arb_jac[l], arb[r] = .5 * K * twist * s.arb_jac[r];
      // third element
      const double stiff = ax == 0 ? p_.heave_stiffness_f : p_.heave_stiffness_r;
      const double coil = ax == 0 ? p_.heave_spring_f : p_.heave_spring_r;
      const double mr = ax == 0 ? p_.heave_motion_ratio_f : p_.heave_motion_ratio_r;
      const double gap = ax == 0 ? p_.heave_gap_f : p_.heave_gap_r;
      if (stiff == 0. && coil == 0.) {
        heave[l] = heave[r] = T(0.0);
        continue;
      }
      T travel, jl, jr;
      if (ax == 0) {
        travel = .5 * (s.spring_m[l] + s.spring_m[r]) / mr;
        jl = .5 / mr * s.spring_jac[l], jr = .5 / mr * s.spring_jac[r];
      } else {
        const auto slider = suspension_smooth_lookup(T(.5 * (s.arb_m[l] + s.arb_m[r])), p_.rear_third_bar_travel,
                                                     p_.rear_third_device_compression);
        travel = slider.first;
        jl = .5 * slider.second * s.arb_jac[l], jr = .5 * slider.second * s.arb_jac[r];
      }
      const T compression = vmax(T(0.0), T(travel - gap), k, 1e-5);
      const double initial = std::max(0., -gap);
      T force = -(stiff * (compression * compression - initial * initial) + coil * travel);
      const double istroke = ax == 0 ? p_.endstop_heave_initial_stroke_f : p_.endstop_heave_initial_stroke_r,
                   htravel = ax == 0 ? p_.endstop_heave_travel_f : p_.endstop_heave_travel_r;
      const T cc = istroke + travel;
      const T pen = vmax(T(0.0), T(cc - htravel), k, 1e-5) - vmax(T(0.0), T(-cc), k, 1e-5);
      force = force - p_.endstop_stiffness * pen;
      heave[l] = force * jl, heave[r] = force * jr;
    }
    std::array<T, 4> wheel_force;
    for (int i = 0; i < 4; ++i) {
      susp[i] = spring[i] + damper[i] + arb[i] + bump[i] + heave[i] + axle[i];
      wheel_force[i] = susp[i] + out.Fz[i] - (i < 2 ? p_.m_t_f : p_.m_t_r) * G;
    }
    // aerodynamics (default model, attitude map; velocity / pitch tables are zero)
    T aero_x, aero_y, aero_z, aero_my;
    {
      const T &vx = x[sx::vx], &vy = x[sx::vy];
      const double q = 0.5 * p_.c_d * p_.air_density * p_.A;
      aero_x = -q * vx * vabs(vx, k, 1e-2), aero_y = -q * vy * vabs(vy, k, 1e-2);
      // lift: the coefficient's increment over the speed (table, linear, clamped)
      aero_z = 0.5 * (p_.c_l + detail::interp1(p_.cl_speed, p_.cl_delta, vx)) * p_.air_density * p_.A * vx * vx;
      auto bound = [&](const T & v, double lo, double hi) -> T {
        if (k.smooth) {
          // C1 at 0 already; blend the two branch scales smoothly
          const T sel = detail::select(v, T(1.0), T(0.0), k, 1e-4);
          return sel * (hi * tanh(v / hi)) + (1.0 - sel) * (-lo * tanh(v / (-lo)));
        }
        return value(v) >= 0. ? T(hi * tanh(v / hi)) : T(-lo * tanh(v / (-lo)));
      };
      const T U = vmax(vabs(vx, k, 1e-2), T(p_.att_minimum_speed), k, 1e-2);
      const T theta = x[sx::theta] + p_.att_unsteady_gain * (p_.att_wheelbase * x[sx::thetad] - x[sx::vz]) / U;
      const T dz = x[sx::z] - p_.att_reference_z;
      const T hf = dz - p_.att_front_distance * theta, hr = dz + (p_.att_wheelbase - p_.att_front_distance) * theta;
      const T lift = bound(T(p_.att_lift_front_gradient * hf + p_.att_lift_rear_gradient * hr), p_.att_lift_delta_min,
                           p_.att_lift_delta_max);
      const T balance = bound(T(p_.att_balance_front_gradient * hf + p_.att_balance_rear_gradient * hr),
                              p_.att_balance_delta_min, p_.att_balance_delta_max);
      aero_z = aero_z * (1. + p_.att_lift_gain * lift);
      aero_my = -aero_z * (p_.d_aero_center_cog + detail::interp1(p_.center_pitch, p_.center_shift, x[sx::theta]) +
                           p_.att_center_gain * p_.att_wheelbase * balance);
    }
    // body forces and torques (kinematics branch)
    T Fx = aero_x, Fy = aero_y, Fzb = aero_z - p_.m_sprung * G;
    const T h = p_.h_cg + x[sx::z];
    T Tx(0.0), Ty = aero_my - aero_z * (p_.l_f_sprung - p_.l_f), Tz(0.0);
    for (int i = 0; i < 4; ++i) {
      const double side = i % 2 ? -1. : 1., xb = i < 2 ? p_.l_f_sprung : -p_.l_r_sprung,
                   yb = side * (i < 2 ? p_.b_f : p_.b_r) / 2. - p_.body_cg_y, xplan = i < 2 ? p_.l_f : -p_.l_r;
      Fx += Fbx[i], Fy += Fby[i], Fzb -= susp[i];
      Tx += Fby[i] * h - susp[i] * yb;
      Ty += -Fbx[i] * h + susp[i] * xb;
      Tz += Fby[i] * (xplan + s.contact_x[i]) - Fbx[i] * (s.contact_y[i] - p_.vehicle_cg_y);
      Tx += out.Mx[i] * cos(s.delta[i]), Ty += out.Mx[i] * sin(s.delta[i]), Tz += out.Mz[i];
    }
    auto & dx = out.dx;
    {
      const T cps = cos(x[sx::psi]), sps = sin(x[sx::psi]);
      dx[sx::x] = cps * x[sx::vx] - sps * x[sx::vy];
      dx[sx::y] = sps * x[sx::vx] + cps * x[sx::vy];
    }
    dx[sx::psi] = x[sx::r];
    dx[sx::vx] = Fx / p_.m + x[sx::r] * x[sx::vy];
    dx[sx::vy] = Fy / p_.m - x[sx::r] * x[sx::vx];
    dx[sx::r] = Tz / p_.I_z;
    dx[sx::z] = x[sx::vz], dx[sx::vz] = Fzb / p_.m_sprung;
    dx[sx::phi] = x[sx::phid], dx[sx::phid] = Tx / p_.I_x;
    dx[sx::theta] = x[sx::thetad], dx[sx::thetad] = Ty / p_.I_y;
    out.ax = Fx / p_.m, out.ay = Fy / p_.m;
    for (int i = 0; i < 4; ++i) {
      dx[sx::zw + i] = x[sx::vzw + i];
      dx[sx::vzw + i] = wheel_force[i] / (i < 2 ? p_.m_t_f : p_.m_t_r);
      // tire relaxation
      const T kap = x[sx::kap + i];
      T length = T(p_.relax_long_length);
      const double rec = i < 2 ? p_.relax_long_recovery_front : p_.relax_long_recovery_rear;
      if (rec > 0.) {
        T gate = vclamp(T(-kap / p_.relax_long_gate_width), 0., 1., k, 1e-3);
        gate = gate * gate * (3. - 2. * gate);
        const int rm = u.modes.recovery[i];
        const T on = rm >= 0 ? T(static_cast<double>(rm))
                   : k.smooth ? T(detail::select(T(-kap), T(1.0), T(0.0), k, 1e-4) *
                                  detail::select(T(out.kappa_star[i] - kap), T(1.0), T(0.0), k, 1e-4))
                              : T((value(kap) < 0. && value(out.kappa_star[i]) > value(kap)) ? 1.0 : 0.0);
        length = length + on * gate * (rec - p_.relax_long_length);
      }
      out.guard[gx::rec_kap + i] = value(kap), out.guard[gx::rec_star + i] = value(out.kappa_star[i]) - value(kap);
      const T avx = vabs(s.Vtx[i], k, 1e-2);
      const T tl = length / vclamp(avx, p_.relax_long_vmin, p_.relax_long_vmax, k, 1e-2);
      const T ta = p_.relax_lat_length / vclamp(avx, p_.relax_lat_vmin, p_.relax_lat_vmax, k, 1e-2);
      T k_in = out.kappa_star[i], a_in = out.alpha_star[i];
      if (p_.slip_peaks.enabled) {
        // optimisation tire: the relaxed slips follow the saturated raw slips; the raw excess is priced
        const auto & c = p_.slip_peaks.coef[i];
        const double mirror = i % 2 ? -1.0 : 1.0, f = p_.slip_peaks.slip_frac;
        const int n = p_.slip_peaks.order;
        const T F = vmax(out.Fz[i], T(p_.low_load_boundary), k, 1.0);
        const T am = mirror * a_in;
        const T kpk = detail::peak_of(c[0], c[1], k_in, F), apk = detail::peak_of(c[2], c[3], am, F);
        const T ek = vmax(T(vabs(k_in, k, 1e-1) - f * kpk), T(0.0), k, 1e-1);
        const T ea = vmax(T(vabs(am, k, 1e-1) - f * apk), T(0.0), k, 1e-1);
        out.slip_excess = out.slip_excess + ek * ek + ea * ea;
        k_in = detail::saturate(k_in, kpk, n), a_in = mirror * detail::saturate(am, apk, n);
      }
      dx[sx::kap + i] = (k_in - kap) / tl;
      dx[sx::alp + i] = (a_in - x[sx::alp + i]) / ta;
      // load memory
      const T diff = out.Fz[i] - x[sx::cap + i];
      const int mm = u.modes.memory[i];
      dx[sx::cap + i] = diff * (mm < 0 ? detail::select(diff, T(1.0 / p_.load_memory_build_tau), T(1.0 / p_.load_memory_release_tau), k, 100.0)
                                       : T(mm == 1 ? 1.0 / p_.load_memory_build_tau : 1.0 / p_.load_memory_release_tau));
      out.guard[gx::mem + i] = value(diff);
    }
    // steering
    dx[sx::steer_pos] = s.steer_dpos, dx[sx::steer_vel] = s.steer_acc;
    drivetrain(x, u, s, out);
  }

  void drivetrain(const T * x, const Input<T> & u, const Pre & s, Eval<T> & out) const
  {
    using std::exp;
    using std::pow;
    using std::tanh;
    const Kinks & k = k_;
    const EngineMaps & e = p_.engine;
    auto & dx = out.dx;
    const T thr = u.throttle, thr_pct = 100.0 * u.throttle;
    const T coupled = x[sx::w_ax] * x[sx::i_cur] * p_.transmission_ratio;
    const T w_eng = vmax(vmin(x[sx::w_dec], T(p_.engine_decoupled_max_omega), k, 1e-1), coupled, k, 1e-1);
    const T rpm = w_eng * (30.0 / M_PI);
    out.omega_engine = w_eng;
    // current gear (closest ratio) and the shift request
    int gear = 1;
    {
      double best = 1e300;
      for (std::size_t g = 0; g < p_.gear_table.size(); ++g)
        if (std::abs(value(x[sx::i_cur]) - p_.gear_table[g]) < best) best = std::abs(value(x[sx::i_cur]) - p_.gear_table[g]), gear = g + 1;
    }
    out.gear = gear;
    const int n_gears = static_cast<int>(p_.gear_table.size());
    const int request = std::clamp(u.gear_request >= 1 ? u.gear_request : u.gear_desired, 1, n_gears);
    const bool prescribed = !std::isnan(u.ratio_target);
    const double shift_request = prescribed ? 0.0 : (request > gear ? 1.0 : (request < gear ? -1.0 : 0.0));
    // identified boost (evaluate_boost); the simulator's learned boost residual is not part of the model
    const T * b = x + sx::boost;
    T boost_kPa;
    {
      T capacity = detail::interp2(e.boost_thr, e.boost_rpm, e.capacity, thr_pct, rpm);
      if (e.capacity_rpm_exponent > 0.0 && value(rpm) > e.capacity_extrapolation_rpm) {
        const double span = e.capacity_throttle_end - e.capacity_throttle_start;
        const T share = vclamp(T((thr_pct - e.capacity_throttle_start) / span), 0., 1., k, 1e-2);
        capacity = capacity + share * (capacity + 100.0) *
                                (pow(T(rpm / e.capacity_extrapolation_rpm), e.capacity_rpm_exponent) - 1.0);
      }
      const T rpm_aim = vmax(rpm, T(e.aim_min_rpm), k, 1.0);
      T aim = detail::interp2(e.boost_thr, e.boost_rpm, e.aim, thr_pct, rpm_aim) + e.aim_offset;
      if (u.push_to_pass) {
        aim = aim + detail::interp2(e.boost_thr, e.boost_rpm, e.aim_p2p, thr_pct, rpm_aim);
        capacity = capacity * (1.0 + e.p2p_capacity_gain);
      }
      const bool up = shift_request > 0.5, down = shift_request < -0.5;
      const double cut_up = (up || value(b[6]) > 0.0) ? 1.0 : 0.0, cut_down = (down || value(b[7]) > 0.0) ? 1.0 : 0.0;
      const T shift_cut = prescribed ? u.boost_cut : T(std::clamp(e.cut_depth_up * cut_up + e.cut_depth_down * cut_down, 0.0, 1.0));
      boost_kPa = vclamp(T(b[3] + b[4]), e.pressure_min, e.pressure_max, k, 1e-1);
      const T error = boost_kPa - aim;
      const T limit = vmax(capacity, T(0.0), k, 1e-1);
      const T feedforward = e.wastegate_feedforward * vmax(T(capacity - aim), T(0.0), k, 1e-1);
      const T ilo = -vmin(feedforward, T(e.integral_min), k, 1e-1), ihi = limit - feedforward;
      const Modes & md = u.modes;
      // the integral as the wastegate sees it: clamped to [ilo, ihi] (a given branch: the bound itself or inside)
      const T integ_c = md.integral == 1 ? ihi : md.integral == 2 ? ilo : md.integral == 0 ? b[2]
                                               : T(vmin(vmax(b[2], ilo, k, 1e-1), ihi, k, 1e-1));
      const T wg_raw = feedforward + e.k_proportional * error + integ_c;
      const T wastegate = md.wastegate == 0 ? wg_raw : md.wastegate == 1 ? limit : md.wastegate == 2 ? T(0.0)
                                               : T(vmin(vmax(wg_raw, T(0.0), k, 1e-1), limit, k, 1e-1));
      out.guard[gx::int_hi] = value(b[2]) - value(ihi), out.guard[gx::int_lo] = value(ilo) - value(b[2]);
      out.guard[gx::wg_raw] = value(wg_raw), out.guard[gx::wg_limit] = value(limit);
      const T n = (rpm - e.rpm_reference) / 1000.0;
      const T tau_rise = e.tau_spool_rise * exp(e.spool_rpm_slope * n) / (1.0 + e.spool_feedback * vmax(b[0], T(0.0), k, 1e-1) / 100.0);
      const T c = (capacity - wastegate) * (1.0 - shift_cut);
      if (md.spool >= 0) {
        dx[sx::boost + 0] = (c - b[0]) * (md.spool == 1 ? T(1.0 / tau_rise) : T(1.0 / e.tau_spool_fall));
      } else {
        dx[sx::boost + 0] = (c - b[0]) * detail::select(T(c - b[0]), T(1.0 / tau_rise), T(1.0 / e.tau_spool_fall), k, 1e-1);
        if (!k.smooth && value(c) == value(b[0])) dx[sx::boost + 0] = (c - b[0]) / tau_rise;
      }
      out.guard[gx::spool] = value(c) - value(b[0]);
      dx[sx::boost + 1] = (b[0] - b[1]) / e.tau_spool_second;
      const T drive = e.k_integral * error;
      out.guard[gx::drive] = value(drive);
      if (md.integral >= 0) {
        // integrating inside, else pulled to the bound it is held at (the simulator's clamp relaxation)
        dx[sx::boost + 2] = md.integral == 0 ? drive : T(((md.integral == 1 ? ihi : ilo) - b[2]) / e.integral_clamp_time_s);
      } else if (k.smooth) {
        // pulled back into [ilo, ihi] outside, integrating inside
        const T above = detail::select(T(b[2] - ihi), T(1.0), T(0.0), k, 1e-1),
                below = detail::select(T(ilo - b[2]), T(1.0), T(0.0), k, 1e-1);
        dx[sx::boost + 2] = above * vmin(drive, T((ihi - b[2]) / e.integral_clamp_time_s), k, 1e-1) +
                            below * vmax(drive, T((ilo - b[2]) / e.integral_clamp_time_s), k, 1e-1) +
                            (1.0 - above - below) * drive;
      } else if (value(b[2]) > value(ihi)) {
        dx[sx::boost + 2] = vmin(drive, T((ihi - b[2]) / e.integral_clamp_time_s), k);
      } else if (value(b[2]) < value(ilo)) {
        dx[sx::boost + 2] = vmax(drive, T((ilo - b[2]) / e.integral_clamp_time_s), k);
      } else if ((value(b[2]) <= value(ilo) && value(drive) < 0.0) || (value(b[2]) >= value(ihi) && value(drive) > 0.0)) {
        dx[sx::boost + 2] = T(0.0);
      } else {
        dx[sx::boost + 2] = drive;
      }
      dx[sx::boost + 3] = (b[1] - b[3]) / e.tau_pressure;
      const T area = 1.0 - exp(-(md.bounded ? thr_pct : T(vmax(thr_pct, T(0.0), k, 1e-2))) / e.plenum_throttle_scale);
      const T demand = area * vmax(rpm, T(0.0), k, 1.0) / e.rpm_reference;
      dx[sx::boost + 5] = (demand - b[5]) / e.demand_filter_time_s;
      const T absolute = (vmax(boost_kPa, T(e.pressure_min), k, 1e-1) + 100.0) / 100.0;
      dx[sx::boost + 4] = -b[4] / e.tau_deficit - e.plenum_gain * dx[sx::boost + 5] * absolute;
      const double fall_rate = 1.0 / std::max(e.cut_extend_s, 1e-3);
      dx[sx::boost + 6] = up ? T((1.0 - b[6]) / e.cut_hold_rise_time_s) : (value(b[6]) > 0.0 ? T(-fall_rate) : T(0.0));
      dx[sx::boost + 7] = down ? T((1.0 - b[7]) / e.cut_hold_rise_time_s) : (value(b[7]) > 0.0 ? T(-fall_rate) : T(0.0));
      if (prescribed) dx[sx::boost + 6] = dx[sx::boost + 7] = T(0.0);
    }
    out.boost_kPa = boost_kPa;
    // engine torque input (crank_torque_Nm)
    auto crank = [&](const T & r, const T & tp, const T & bk, bool fuel_cut) -> T {
      if (fuel_cut || value(r) > e.rev_limit_rpm) return detail::interp1(e.torque_rpm, e.fuel_cut_torque, r);
      const T part = detail::interp2(e.torque_rpm, e.torque_thr, e.part, r, tp) +
                     detail::interp2(e.torque_rpm, e.torque_thr, e.part_boost, r, tp) * bk;
      const T wot = detail::interp2(e.torque_rpm, e.torque_boost, e.wot, r, bk);
      const T w = vclamp(T((tp - e.wot_blend_start) / (e.wot_blend_end - e.wot_blend_start)), 0., 1., k, 1e-2);
      return (1.0 - w) * part + w * wot;
    };
    const bool fuel_cut = value(x[sx::overrun]) >= e.fuel_cut_delay_s;
    const bool shift_cut_active = (u.t_up >= e.shift_cut_up_start && u.t_up < e.shift_cut_up_end) ||
                                  (u.t_down >= e.shift_cut_down_start && u.t_down < e.shift_cut_down_end);
    T m_input = crank(rpm, thr_pct, boost_kPa, fuel_cut);
    if (u.modes.fuel_cut >= 0) {
      m_input = crank(rpm, thr_pct, boost_kPa, u.modes.fuel_cut == 1);
    } else if (k.smooth) {
      // the overrun fuel cut blended in over the timer (width 10 ms around the delay)
      const T on = detail::select(T(x[sx::overrun] - e.fuel_cut_delay_s), T(1.0), T(0.0), k.event(), 10.0);
      m_input = crank(rpm, thr_pct, boost_kPa, false) * (1.0 - on) + crank(rpm, thr_pct, boost_kPa, true) * on;
    }
    const bool slipping = value(x[sx::w_dec]) > value(coupled);
    if (slipping && value(coupled) < p_.engine_decoupled_scale_max_omega) m_input = m_input * p_.engine_decoupled_torque_scale;
    const T w_dec_input = detail::interp1(e.launch_thr, e.launch_rpm, thr_pct) * (M_PI / 30.0);
    const double i_target = prescribed ? u.ratio_target : p_.gear_table.at(u.gear_desired - 1);
    const double w2 = p_.gear_pt2_omega;
    dx[sx::i_cur] = x[sx::i_rate];
    dx[sx::i_rate] = w2 * w2 * (i_target - x[sx::i_cur]) - 2.0 * p_.gear_pt2_damping * w2 * x[sx::i_rate];
    dx[sx::m_eng] = (m_input - x[sx::m_eng]) / p_.T_engine_torque;
    out.guard[gx::lift] = e.fuel_cut_throttle_max - value(thr_pct), out.guard[gx::rpm] = value(rpm) - e.fuel_cut_rpm_min;
    out.guard[gx::timer] = value(x[sx::overrun]) - e.fuel_cut_delay_s;
    if (u.modes.fuel_cut >= 0) {
      // the fuel cut given: the timer that decides it is integrated outside (it stands still here)
      dx[sx::overrun] = T(0.0);
    } else if (k.smooth) {
      // overrun timer: counting while lifted (fuel_cut_throttle_max, fuel_cut_rpm_min), else reset (smooth switch)
      const T lifted = detail::select(T(e.fuel_cut_throttle_max - thr_pct), T(1.0), T(0.0), k.event(), 100.0) *
                       detail::select(T(rpm - e.fuel_cut_rpm_min), T(1.0), T(0.0), k.event(), 1e4);
      dx[sx::overrun] = lifted + (1.0 - lifted) * (-x[sx::overrun] / e.fuel_cut_timer_reset_s);
    } else {
      dx[sx::overrun] = (value(thr_pct) <= e.fuel_cut_throttle_max && value(rpm) >= e.fuel_cut_rpm_min)
                          ? T(1.0) : T(-x[sx::overrun] / e.fuel_cut_timer_reset_s);
    }
    dx[sx::w_dec] = (w_dec_input - x[sx::w_dec]) / p_.T_omega_engine_decoupled;
    // rotating parts
    T I_rear = T(2.0 * p_.I_wheel_rear);
    if (!slipping) I_rear = I_rear + (x[sx::i_cur] * p_.transmission_ratio) * (x[sx::i_cur] * p_.transmission_ratio) * p_.I_engine;
    std::array<T, 4> brake;
    for (int i = 0; i < 4; ++i)
      brake[i] = (u.modes.bounded ? u.p[i] : T(vmax(u.p[i], T(0.0), k, 1e4))) * p_.brake_moment_per_Pa;
    const bool in_shifting = std::abs((i_target - value(x[sx::i_cur])) / i_target) > 0.1;
    T engine_torque = x[sx::m_eng];
    if (prescribed) {
      const T drag = e.shift_cut_drag_scale * crank(rpm, T(0.0), T(0.0), true);
      engine_torque = ((1.0 - u.ecu_cut) * engine_torque + u.ecu_cut * drag) * (1.0 - u.ratio_cut);
    } else if (shift_cut_active) {
      engine_torque = e.shift_cut_drag_scale * crank(rpm, T(0.0), T(0.0), true);
    }
    if (prescribed) {
      // the cuts are inputs
    } else if (k.smooth) {
      // torque cut while the ratio is more than 10 % off its target: smooth over 1 % of the ratio
      const T rel = vabs(T((i_target - x[sx::i_cur]) / i_target), k, 1e-2);
      engine_torque = engine_torque * detail::select(T(0.1 - rel), T(1.0), T(0.0), k.event(), 10.0);
    } else if (in_shifting) {
      engine_torque = T(0.0);
    }
    out.engine_torque = engine_torque;
    const T inertia = -e.shift_inertia_scale * p_.I_engine * x[sx::w_ax] * p_.transmission_ratio * dx[sx::i_cur];
    const T clutch_max = vmax(T(0.0), T(w_eng * p_.clutch_slope - p_.clutch_engagement_start * p_.clutch_slope), k, 1.0);
    const T clutch = vmin(vmax(T(engine_torque + inertia), T(-clutch_max), k, 1.0), clutch_max, k, 1.0);
    const T trans = clutch * x[sx::i_cur] * p_.transmission_ratio * p_.drivetrain_efficiency;
    const T w_mean = (x[sx::w_fl] + x[sx::w_fr] + 2.0 * x[sx::w_ax]) / 4.0;
    const T I_low = vmax(T(0.0), T(p_.low_speed_inertia_scale * p_.I_wheel_rear * (1.0 - w_mean / p_.low_speed_inertia_omega)), k, 1e-3);
    std::array<T, 4> load;
    for (int i = 0; i < 4; ++i) load[i] = (out.Fx[i] + out.Fz[i] * p_.c_rr) * out.R_eff[i];
    const T w_ax_dot = (trans - load[2] - load[3] - brake[2] - brake[3]) / (I_rear + 2.0 * I_low);
    const int lm = u.modes.lsd;
    T lsd;
    dx[sx::lsd_cap] = T(0.0);
    if (p_.LSD_model == Params::LsdModel::legacy) {
      out.guard[gx::lsd] = value(trans);
      const T lsd_ratio = lm < 0 ? detail::select(trans, T(p_.LSD_lock_drive), T(p_.LSD_lock_coast), k, 100.0)
                                 : T(lm == 1 ? p_.LSD_lock_drive : p_.LSD_lock_coast);
      const T mag = lm < 0 ? T(vabs(trans, k, 100.0)) : T(lm == 1 ? trans : T(-trans));
      const T capacity = lsd_ratio * (p_.LSD_coast_magnitude ? mag : trans);
      lsd = tanh(x[sx::w_df]) * vmax(T(p_.LSD_preload), capacity, k, 10.0);
      out.lsd_input = trans, out.lsd_limit = vabs(lsd, k, 10.0);
    } else {
      // stick_slip: the ramps see the crown-wheel torque (carrier: without the inertia reaction of the engine lumped
      // onto the rear axle), the capacity follows it with a first-order lag (state lsd_cap) when a lag is set
      const T input = p_.LSD_input_carrier ? T(trans - (I_rear - 2.0 * p_.I_wheel_rear) * w_ax_dot) : trans;
      const T cap_in = p_.LSD_capacity_tau > 0.0 ? x[sx::lsd_cap] : input;
      out.guard[gx::lsd] = value(cap_in);
      const T lock = lm < 0 ? detail::select(cap_in, T(p_.LSD_lock_drive), T(p_.LSD_lock_coast), k, 100.0)
                            : T(lm == 1 ? p_.LSD_lock_drive : p_.LSD_lock_coast);
      // kinetic capacity per wheel (half the left-right difference), static friction inside the stick band
      const T capacity = 0.5 * vmax(T(p_.LSD_preload), T(lock * vabs(cap_in, k, 100.0)), k, 10.0);
      const double band = p_.LSD_stick_band;
      const T w_abs = vabs(x[sx::w_df], k, 1e-2 * band);
      const T sliding = vclamp(T((w_abs - band) / band), 0.0, 1.0, k, 1e-2);
      const T limit = capacity * (p_.LSD_static_ratio + (1.0 - p_.LSD_static_ratio) * sliding);
      // stick torque: drives w_df to zero with the stick time constant through the differential's equation,
      // saturated at the limit (Coulomb friction); clearly sliding, it never drives the relative motion
      const T inertia = p_.I_wheel_rear + I_low;
      const T stick = inertia * x[sx::w_df] / p_.LSD_stick_tau - 0.5 * (load[2] + brake[2] - load[3] - brake[3]);
      T torque = vmin(vmax(stick, T(-limit), k, 10.0), limit, k, 10.0);
      const T fade = vmax(T(0.0), T(1.0 - vmax(T(w_abs - band), T(0.0), k, 1e-2 * band) / band), k, 1e-2);
      torque = detail::select(T(-torque * x[sx::w_df]), T(torque * fade), torque, k, 1.0);
      lsd = torque;
      out.lsd_input = input, out.lsd_limit = limit;
      if (p_.LSD_capacity_tau > 0.0) {
        // build-up with the capacity time constant, release (|input| falling or a sign change) with its own
        const T lagged = x[sx::lsd_cap];
        const bool releasing = std::abs(value(input)) < std::abs(value(lagged)) || value(input) * value(lagged) < 0.0;
        dx[sx::lsd_cap] = (input - lagged) / (releasing ? p_.LSD_release_tau : p_.LSD_capacity_tau);
      }
    }
    out.lsd_torque = lsd;
    dx[sx::w_fl] = (-load[0] - brake[0]) / (p_.I_wheel_front + I_low);
    dx[sx::w_fr] = (-load[1] - brake[1]) / (p_.I_wheel_front + I_low);
    dx[sx::w_ax] = w_ax_dot;
    dx[sx::w_df] = (-2.0 * lsd - load[2] - brake[2] + load[3] + brake[3]) / (2.0 * (p_.I_wheel_rear + I_low));
    if (!k.smooth) {
      for (int i = sx::w_fl; i <= sx::w_ax; ++i)
        if (value(x[i]) < 1e-5) dx[i] = vmax(T(0.0), dx[i], k);
      if (value(x[sx::w_ax]) + value(x[sx::w_df]) < 1e-5) dx[sx::w_df] = vmax(T(0.0), dx[sx::w_df], k);
      if (value(x[sx::w_ax]) - value(x[sx::w_df]) < 1e-5) dx[sx::w_df] = vmin(T(0.0), dx[sx::w_df], k);
    }
  }

  template <class U>
  friend class Model;
};

// ------------------------------------------------------------------------------------------- load solves
template <class T>
void Model<T>::prepare(const T * x, const Input<T> & u, Pre & s) const
{
  prepare_impl(x, u, s);
}

template <class T>
std::array<double, 4> Model<T>::solve_loads(const Prep<double> & pre, const double * x, std::array<double, 4> F,
                                            std::array<double, 4> * slope) const
{
  // Newton with the exact slope (Dual1<1> on the load) and a positivity safeguard
  const Model<Dual1<1>> m1(p_, k_);
  const Prep<Dual1<1>> p1 = convert<Dual1<1>>(pre);
  std::array<Dual1<1>, sx::N> x1;
  for (int j = 0; j < sx::N; ++j) x1[j] = x[j];
  for (int i = 0; i < 4; ++i) {
    if (slope) (*slope)[i] = 1.0;
    if (pre.d[i] <= 0.0) {
      F[i] = 0.001;
      continue;
    }
    if (!(F[i] > 1.0)) F[i] = p_.corner_weights[i] * G;
    for (int it = 0; it < 50; ++it) {
      const auto c = m1.contact(x1.data(), p1, i, Dual1<1>::variable(F[i], 0));
      const double r = c.res.v, dr = c.res.g[0];
      if (slope) (*slope)[i] = dr;
      double Fn = F[i] - (dr != 0.0 ? r / dr : 0.0);
      if (!(Fn > 0.0)) Fn = 0.5 * F[i];
      const bool done = std::abs(Fn - F[i]) < 1e-10 * std::max(1.0, F[i]);
      F[i] = Fn;
      if (done) break;
    }
  }
  return F;
}

template <class T>
void Model<T>::xdot(const T * x, const Input<T> & u, Eval<T> & out, std::array<double, 4> * guess) const
{
  Pre pre;
  prepare(x, u, pre);
  std::array<double, sx::N> xv;
  for (int j = 0; j < sx::N; ++j) xv[j] = value(x[j]);
  std::array<double, 4> slope;
  std::array<double, 4> F;
  std::array<T, 4> Fz;
  if constexpr (std::is_same_v<T, double>) {
    F = solve_loads(pre, xv.data(), guess ? *guess : std::array<double, 4>{0, 0, 0, 0}, &slope);
    Fz = F;
  } else {
    const Model<double> md(p_, k_);
    F = md.solve_loads(convert<double>(pre), xv.data(), guess ? *guess : std::array<double, 4>{0, 0, 0, 0}, &slope);
    // one Newton step in T at the root: F_T = F - r_T(F) / r'(F) (exact first derivatives)
    for (int i = 0; i < 4; ++i)
      Fz[i] = F[i] <= 0.001 ? T(F[i]) : T(F[i] - contact(x, pre, i, T(F[i])).res / slope[i]);
  }
  if (guess) *guess = F;
  assemble(x, u, pre, Fz, out);
}

/// Optimisation tire (Params::SlipPeaks): scan each wheel's pure-slip force peaks over the load (its gauge pressure,
/// zero camber, MF frame), fit them as cubics in Fz [kN] and enable the saturation with the given excess threshold
/// (fraction of the peak) and saturation order (even).
inline void fit_slip_peaks(Params & p, double slip_frac, int order)
{
  if (order < 2 || order % 2) throw std::invalid_argument("fit_slip_peaks: order must be even and >= 2");
  const Kinks exact{};
  for (int i = 0; i < 4; ++i) {
    const double gauge = p.inflation[i] - p.atmosphere;
    std::vector<double> fz;
    std::array<std::vector<double>, 4> pk;
    for (double F = 500.0; F <= 12000.0; F += 250.0) {
      double best[4] = {0.0, 0.0, 0.0, 0.0}, arg[4] = {0.0, 0.0, 0.0, 0.0};
      for (int j = 1; j <= 800; ++j) {
        const double x = 0.0005 * j;
        const double fx_p = mf62(p.tire[i], F, 0.0, x, 0.0, gauge, exact).Fx;
        const double fx_m = -mf62(p.tire[i], F, 0.0, -x, 0.0, gauge, exact).Fx;
        const double fy_p = std::abs(mf62(p.tire[i], F, x, 0.0, 0.0, gauge, exact).Fy);
        const double fy_m = std::abs(mf62(p.tire[i], F, -x, 0.0, 0.0, gauge, exact).Fy);
        const double v[4] = {fx_p, fx_m, fy_p, fy_m};
        for (int c = 0; c < 4; ++c)
          if (v[c] > best[c]) best[c] = v[c], arg[c] = x;
      }
      fz.push_back(F / 1000.0);
      for (int c = 0; c < 4; ++c) pk[c].push_back(std::min(arg[c], 0.25));
    }
    // least squares cubic in kN (normal equations)
    for (int c = 0; c < 4; ++c) {
      double A[4][5] = {};
      for (std::size_t r = 0; r < fz.size(); ++r) {
        double b[4] = {1.0, fz[r], fz[r] * fz[r], fz[r] * fz[r] * fz[r]};
        for (int a = 0; a < 4; ++a) {
          for (int d = 0; d < 4; ++d) A[a][d] += b[a] * b[d];
          A[a][4] += b[a] * pk[c][r];
        }
      }
      for (int a = 0; a < 4; ++a)
        for (int r = a + 1; r < 4; ++r) {
          const double m = A[r][a] / A[a][a];
          for (int d = a; d < 5; ++d) A[r][d] -= m * A[a][d];
        }
      std::array<double, 4> coef{};
      for (int a = 3; a >= 0; --a) {
        double acc = A[a][4];
        for (int d = a + 1; d < 4; ++d) acc -= A[a][d] * coef[d];
        coef[a] = acc / A[a][a];
      }
      p.slip_peaks.coef[i][c] = coef;
    }
  }
  p.slip_peaks.enabled = true, p.slip_peaks.slip_frac = slip_frac, p.slip_peaks.order = order;
}
}  // namespace tam::ocd::flagship_ad
