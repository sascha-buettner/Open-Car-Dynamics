// Copyright 2026 TUM Autonomous Motorsport
#pragma once
// Parameters of the flagship vehicle (OCD double track with suspension kinematics tables, corner weights, damper
// curves, end stops, heave elements, radial tire lookup with load memory and MF6.2 tires, aero attitude map,
// drivetrain with the identified engine, damped PT2 steering actuator), read from the simulator's composed
// parameters ('name value' lines, arrays as name.n / name.<i>).
// Only the configuration the flagship runs is supported; load() rejects every other feature switch.

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "ocd_flagship_ad_cpp/common.hpp"
#include "ocd_flagship_ad_cpp/mf62.hpp"
#include "ocd_flagship_ad_cpp/tables.hpp"

namespace tam::ocd::flagship_ad
{
/// MF6.2 vertical / effective-radius coefficients (the simulator's MF62Vertical).
struct Mf62Vertical
{
  double UNLOADED_RADIUS, WIDTH, ASPECT_RATIO, RIM_RADIUS, LONGVL, FNOMIN, NOMPRES, VERTICAL_STIFFNESS;
  double Q_RE0, Q_V1, Q_V2, Q_FZ2, Q_FCX, Q_FCY, Q_FCY2, Q_CAM1, Q_CAM2, Q_CAM3, Q_FYS1, Q_FYS2, Q_FYS3, PFZ1;
  double BREFF, DREFF, FREFF, BOTTOM_OFFST, BOTTOM_STIFF;
  static Mf62Vertical load(const ParamMap & m, const std::string & prefix)
  {
    auto g = [&](const char * n) { return m.get(prefix + n); };
    return {g("UNLOADED_RADIUS"), g("WIDTH"),  g("ASPECT_RATIO"), g("RIM_RADIUS"), g("LONGVL"), g("FNOMIN"),
            g("NOMPRES"),         g("VERTICAL_STIFFNESS"),        g("Q_RE0"),      g("Q_V1"),   g("Q_V2"),
            g("Q_FZ2"),           g("Q_FCX"),  g("Q_FCY"),        g("Q_FCY2"),     g("Q_CAM1"), g("Q_CAM2"),
            g("Q_CAM3"),          g("Q_FYS1"), g("Q_FYS2"),       g("Q_FYS3"),     g("PFZ1"),   g("BREFF"),
            g("DREFF"),           g("FREFF"),  g("BOTTOM_OFFST"), g("BOTTOM_STIFF")};
  }
};

/// Suspension kinematics table of one axle (travel knots x control knots, column-major in control).
struct KinematicTable
{
  std::vector<double> control, spring, damper, arb, normal_x, normal_y, normal_z, contact_x, contact_y, contact_z,
    jac_x, jac_y, jac_z, angjac_x, angjac_y, angjac_z;
};

/// Identified engine: torque and turbo maps, turbo dynamics and the model's constants.
struct EngineMaps
{
  std::vector<double> boost_thr, boost_rpm, capacity, aim, aim_p2p;
  double aim_min_rpm, aim_offset, capacity_rpm_exponent, cut_depth_down, cut_depth_up, cut_extend_s,
    cut_hold_rise_time_s, demand_filter_time_s, integral_clamp_time_s, integral_min, k_integral, k_proportional,
    p2p_capacity_gain, plenum_gain, plenum_throttle_scale, spool_feedback, spool_rpm_slope, tau_deficit,
    tau_pressure, tau_spool_fall, tau_spool_rise, tau_spool_second, wastegate_feedforward;
  double rpm_reference, pressure_min, pressure_max, capacity_extrapolation_rpm, capacity_throttle_start,
    capacity_throttle_end;
  std::vector<double> torque_rpm, torque_thr, torque_boost, part, part_boost, wot, fuel_cut_torque;
  double rev_limit_rpm, wot_blend_start, wot_blend_end, fuel_cut_delay_s, fuel_cut_rpm_min, fuel_cut_throttle_max;
  double fuel_cut_timer_reset_s;
  double shift_cut_up_start, shift_cut_up_end, shift_cut_down_start, shift_cut_down_end, shift_cut_drag_scale,
    shift_inertia_scale;
  std::vector<double> launch_thr, launch_rpm;
};

struct Params
{
  // chassis
  double m, m_t_f, m_t_r, I_x, I_y, I_z, l, l_f, b_f, b_r, h_cg;
  std::array<double, 4> corner_weights, toe_out, camber_out, inflation, inflation_reference;
  double atmosphere;
  // derived (calculate_dependent_parameters)
  double l_r, m_sprung, l_r_sprung, l_f_sprung, vehicle_cg_y, body_cg_y;
  // suspension
  double c_f, c_r, c_ar_f, c_ar_r, bump_gap_f, bump_gap_r, bump_stiffness_f, bump_stiffness_r;
  double endstop_stiffness, endstop_damping, stroke_bump_front, stroke_bump_rear, stroke_rebound_front,
    stroke_rebound_rear, endstop_heave_initial_stroke_f, endstop_heave_initial_stroke_r, endstop_heave_travel_f,
    endstop_heave_travel_r;
  double heave_stiffness_f, heave_stiffness_r, heave_spring_f, heave_spring_r, heave_motion_ratio_f,
    heave_motion_ratio_r, heave_gap_f, heave_gap_r;
  std::vector<double> rear_third_bar_travel, rear_third_device_compression;
  double damper_motion_ratio_f, damper_motion_ratio_r;
  std::vector<double> damper_speed, damper_bump_f, damper_bump_r, damper_rebound_f, damper_rebound_r;
  std::vector<double> kinematic_travel, kinematic_mean_angle, kinematic_rack;
  KinematicTable kin_front, kin_rear;
  std::array<double, 4> spring_initial_compression;  // corner-weight preloads
  std::array<double, 2> spring_j0;                    // d spring / d q at the design point (front, rear)
  // tires
  std::array<Mf62Params, 4> tire;
  Mf62Vertical vertical_front, vertical_rear;
  double low_load_boundary, load_memory_fraction, load_memory_build_tau, load_memory_release_tau;
  double relax_long_length, relax_long_recovery_front, relax_long_recovery_rear, relax_long_gate_width,
    relax_long_vmin, relax_long_vmax, relax_lat_length, relax_lat_vmin, relax_lat_vmax;
  double c_rr;
  // radial lookup (GenericRadialLookup) and the softening / Fy coupling of the radial law
  std::array<double, 3> radial_speeds;
  std::array<double, 4> radial_pressures;
  std::array<double, 8> radial_loads;
  std::vector<double> radial_front, radial_rear;  // [speed][pressure][load]
  double radial_softening_fraction, radial_force_reference_f, radial_force_reference_r;
  std::array<double, 4> radial_nominal_compression;  // rho0: compliance of the corner weight at v 0, reference p
  /// Gauss-Legendre nodes of the 8 full 1000 N compliance panels per axle (the inflation pressure of the axle):
  /// quadrature weight and the speed-spline knot values / tangents of the stiffness at the node's load
  struct RadialNode
  {
    double w, y[3], d[3];
  };
  std::array<std::array<RadialNode, 128>, 2> radial_nodes;
  // aero
  double air_density, A, c_d, c_l, d_aero_center_cog;
  std::vector<double> cl_speed, cl_delta;            // lift coefficient increment over the speed (linear, clamped)
  std::vector<double> center_pitch, center_shift;    // aero centre translation over the pitch angle
  double att_lift_gain, att_center_gain, att_unsteady_gain, att_reference_z, att_wheelbase, att_front_distance,
    att_lift_front_gradient, att_lift_rear_gradient, att_balance_front_gradient, att_balance_rear_gradient,
    att_lift_delta_min, att_lift_delta_max, att_balance_delta_min, att_balance_delta_max, att_minimum_speed;
  // steering actuator (damped PT2) and Ackermann (fractions all zero: no split)
  double steer_omega, steer_damping, steer_rate_rise, steer_rate_fall, steer_angle_max, steer_offset;
  // drivetrain
  double I_engine, I_wheel_front, I_wheel_rear, transmission_ratio, drivetrain_efficiency, LSD_lock_drive,
    LSD_lock_coast, LSD_preload;
  bool LSD_coast_magnitude;
  // limited-slip differential model: legacy (tanh law, per-wheel lock ratios) or stick_slip (setup-sheet convention:
  // the left-right difference limited to max(preload, lock x |ramp input torque|), static friction inside the stick
  // band, a numerical stick time constant and a first-order capacity build-up / release lag of the ramp torque)
  enum class LsdModel { legacy, stick_slip } LSD_model;
  bool LSD_input_carrier;  // ramp input: the crown-wheel torque without the engine's inertia reaction (else transmission)
  double LSD_static_ratio, LSD_stick_band, LSD_stick_tau, LSD_capacity_tau, LSD_release_tau;
  double T_engine_torque, T_omega_engine_decoupled, gear_pt2_omega, gear_pt2_damping;
  double clutch_engagement_start, clutch_slope, engine_decoupled_max_omega, engine_decoupled_scale_max_omega,
    engine_decoupled_torque_scale;
  double low_speed_inertia_scale, low_speed_inertia_omega;
  double brake_moment_per_Pa;  // pi/4 d^2 r_lever mu (friction coefficient of the single-entry table)
  std::vector<double> gear_table;
  EngineMaps engine;

  /// Optimisation tire (not a simulator parameter; off unless a caller fits it with fit_slip_peaks, model.hpp): the
  /// relaxed slips and the slips passed to the MF6.2 saturate smoothly at the pure-slip peaks, so the forces stay at
  /// their peaks instead of dropping beyond them, and Eval::slip_excess prices the raw slips beyond slip_frac x peak.
  struct SlipPeaks
  {
    bool enabled{false};
    double slip_frac{1.0};
    int order{8};  // saturation x / (1 + (x / pk)^order)^(1 / order), order even
    // per wheel: the peak slips over the load, cubic in Fz [kN], for kappa > 0, kappa < 0, alpha > 0, alpha < 0
    // (alpha in the MF's frame: right wheels mirrored)
    std::array<std::array<std::array<double, 4>, 4>, 4> coef{};
  };
  SlipPeaks slip_peaks;

  static Params load(const std::string & path) { return load(ParamMap::load(path)); }
  static Params load(const ParamMap & m);
};

// ---------------------------------------------------------------------------------------------------------------
// The simulator's double-valued helpers needed at load time (design-point lookups, compliance integrals).
namespace detail
{
inline double radial_stiffness(const Params & p, bool rear, double speed, double gauge, double load);
inline void radial_knots(const Params & p, bool rear, double gauge, double load, double * y, double * d);
}

inline Params Params::load(const ParamMap & m)
{
  const std::string vd = "vehicle_dynamics_double_track.", su = vd + "suspension.", ti = vd + "tire.",
                    ae = vd + "aerodynamics.", dt = "drivetrain.", em = "drivetrain.engine_maps.";
  auto wheels = [&](const std::string & n) {
    return std::array<double, 4>{m.get(n + ".front_left"), m.get(n + ".front_right"), m.get(n + ".rear_left"),
                                 m.get(n + ".rear_right")};
  };
  auto require = [&](const std::string & n, double v) {
    if (std::abs(m.get(n) - v) > 1e-12)
      throw std::invalid_argument("flagship_ad: unsupported configuration " + n + " != " + std::to_string(v));
  };
  require(su + "kinematics.enabled", 1), require(su + "kinematics.material_velocity_enabled", 1);
  require(su + "corner_weights.enabled", 1), require(su + "damper_curve.enabled.front", 1);
  require(su + "damper_curve.enabled.rear", 1), require(su + "endstop.enabled", 1);
  require(su + "resonant_damper.enabled", 0), require(ti + "radial_lookup.enabled", 1);
  require(ti + "radial_lookup.nominal_stiffness", 0), require(ti + "radial_lookup.conditioning.enabled", 0);
  require(ti + "radial_lookup.speed_override.enabled", 0), require(ti + "radial_lookup.stiffness_scale", 1);
  require(ti + "effective_radius_only.enabled", 1), require(ti + "mf62_vertical.enabled", 0);
  require(ti + "fy_radial.mode", 1), require(ti + "fy_relaxation.strength", 0);
  require(ti + "contact.enabled", 0), require(ti + "contact.belt.enabled", 0), require(ti + "sidewall.enabled", 0);
  require(ti + "mfschwift.enabled", 0), require(ti + "force_conditioning.enabled", 0);
  require(dt + "brake_actuator.external_pressure", 1);
  require(dt + "brake_pressure_noise.scale", 0), require("steering_actuator.use_damped_pt2", 1);
  for (double f : m.vec("steering_actuator.ackermann.fraction"))
    if (f != 0.0) throw std::invalid_argument("flagship_ad: Ackermann split not supported");
  {
    const auto mu = m.vec(dt + "brake_friction_coeff");
    if (mu.size() != 1) throw std::invalid_argument("flagship_ad: brake friction must be a single entry (hot)");
  }

  Params p;
  p.m = m.get(vd + "mass_vehicle_kg"), p.m_t_f = m.get(vd + "mass_wheel_kg.front");
  p.m_t_r = m.get(vd + "mass_wheel_kg.rear");
  p.I_x = m.get(vd + "moment_of_inertia_kgpm2.x"), p.I_y = m.get(vd + "moment_of_inertia_kgpm2.y");
  p.I_z = m.get(vd + "moment_of_inertia_kgpm2.z");
  p.l = m.get(vd + "wheelbase_m"), p.b_f = m.get(vd + "track_width_m.front");
  p.b_r = m.get(vd + "track_width_m.rear");
  p.l_f = m.get(vd + "cog.distance_from_front_axle_m"), p.h_cg = m.get(vd + "cog.height_m");
  p.corner_weights = wheels(su + "corner_weights.kg"), p.toe_out = wheels(su + "toe_out_rad");
  p.camber_out = wheels(su + "camber_out_rad"), p.inflation = wheels(ti + "inflation_absolute_Pa");
  p.inflation_reference = wheels(ti + "inflation_reference_absolute_Pa"), p.atmosphere = m.get(ti + "atmosphere_Pa");
  p.l_r = p.l - p.l_f;
  p.m_sprung = p.m - 2 * p.m_t_f - 2 * p.m_t_r;
  p.l_r_sprung = (p.m * p.l_r - 2 * p.m_t_f * p.l) / p.m_sprung;
  p.l_f_sprung = p.l - p.l_r_sprung;
  {
    double total = 0., moment = 0., sprung_moment = 0.;
    for (int i = 0; i < 4; ++i) {
      const double side = i % 2 ? -1. : 1., y = side * (i < 2 ? p.b_f : p.b_r) / 2.;
      total += p.corner_weights[i], moment += p.corner_weights[i] * y;
      sprung_moment += (p.corner_weights[i] - (i < 2 ? p.m_t_f : p.m_t_r)) * y;
    }
    if (std::abs(total - p.m) > 1e-5) throw std::invalid_argument("flagship_ad: corner weights != mass");
    p.vehicle_cg_y = moment / p.m, p.body_cg_y = sprung_moment / p.m_sprung;
  }

  p.c_f = m.get(su + "vehicle_spring_stiffness_Npm.front"), p.c_r = m.get(su + "vehicle_spring_stiffness_Npm.rear");
  p.c_ar_f = m.get(su + "antirollbar_virtual_spring_stiffness_Npm.front"), p.c_ar_r = m.get(su + "antirollbar_virtual_spring_stiffness_Npm.rear");
  p.bump_gap_f = m.get(su + "bump_stop_gap_m.front"), p.bump_gap_r = m.get(su + "bump_stop_gap_m.rear");
  p.bump_stiffness_f = m.get(su + "bump_stop_stiffness_Npm2.front");
  p.bump_stiffness_r = m.get(su + "bump_stop_stiffness_Npm2.rear");
  p.endstop_stiffness = m.get(su + "endstop.stiffness_Npm"), p.endstop_damping = m.get(su + "endstop.damping_Nspm");
  p.stroke_bump_front = m.get(su + "endstop.bump_travel_m.front");
  p.stroke_bump_rear = m.get(su + "endstop.bump_travel_m.rear");
  p.stroke_rebound_front = m.get(su + "endstop.rebound_travel_m.front");
  p.stroke_rebound_rear = m.get(su + "endstop.rebound_travel_m.rear");
  p.endstop_heave_initial_stroke_f = m.get(su + "endstop.heave_initial_stroke_m.front");
  p.endstop_heave_initial_stroke_r = m.get(su + "endstop.heave_initial_stroke_m.rear");
  p.endstop_heave_travel_f = m.get(su + "endstop.heave_travel_m.front");
  p.endstop_heave_travel_r = m.get(su + "endstop.heave_travel_m.rear");
  p.heave_stiffness_f = m.get(su + "heave.rubber_stiffness_Npm2.front");
  p.heave_stiffness_r = m.get(su + "heave.rubber_stiffness_Npm2.rear");
  p.heave_spring_f = m.get(su + "heave.spring_stiffness_Npm.front"), p.heave_spring_r = m.get(su + "heave.spring_stiffness_Npm.rear");
  p.heave_motion_ratio_f = m.get(su + "heave.wheel_device_motion_ratio.front");
  p.heave_motion_ratio_r = m.get(su + "heave.wheel_device_motion_ratio.rear");
  p.heave_gap_f = m.get(su + "heave.device_gap_m.front"), p.heave_gap_r = m.get(su + "heave.device_gap_m.rear");
  p.rear_third_bar_travel = m.vec(su + "heave.rear_bar_travel_m");
  p.rear_third_device_compression = m.vec(su + "heave.rear_device_compression_m");
  p.damper_motion_ratio_f = m.get(su + "damper_curve.wheel_damper_motion_ratio.front");
  p.damper_motion_ratio_r = m.get(su + "damper_curve.wheel_damper_motion_ratio.rear");
  p.damper_speed = m.vec(su + "damper_curve.speed_mps");
  p.damper_bump_f = m.vec(su + "damper_curve.bump_force_N.front");
  p.damper_bump_r = m.vec(su + "damper_curve.bump_force_N.rear");
  p.damper_rebound_f = m.vec(su + "damper_curve.rebound_force_N.front");
  p.damper_rebound_r = m.vec(su + "damper_curve.rebound_force_N.rear");
  p.kinematic_travel = m.vec(su + "kinematics.travel_m");
  p.kinematic_mean_angle = m.vec(su + "kinematics.steering_mean_angle_rad");
  p.kinematic_rack = m.vec(su + "kinematics.rack_m");
  for (int axle = 0; axle < 2; ++axle) {
    const std::string s = axle == 0 ? ".front" : ".rear";
    KinematicTable & t = axle == 0 ? p.kin_front : p.kin_rear;
    auto v = [&](const char * n) { return m.vec(su + "kinematics." + n + s); };
    t.control = v("control_m"), t.spring = v("spring"), t.damper = v("damper"), t.arb = v("arb");
    t.normal_x = v("normal_x"), t.normal_y = v("normal_y"), t.normal_z = v("normal_z");
    t.contact_x = v("contact_x"), t.contact_y = v("contact_y"), t.contact_z = v("contact_z");
    t.jac_x = v("jac_x"), t.jac_y = v("jac_y"), t.jac_z = v("jac_z");
    t.angjac_x = v("angjac_x"), t.angjac_y = v("angjac_y"), t.angjac_z = v("angjac_z");
  }
  constexpr double G = 9.81;
  for (int i = 0; i < 4; ++i) {
    const KinematicTable & t = i < 2 ? p.kin_front : p.kin_rear;
    const double jz = suspension_map(0.0, 0.0, p.kinematic_travel, t.control, t.jac_z).value;
    p.spring_initial_compression[i] =
      (p.corner_weights[i] * jz - (i < 2 ? p.m_t_f : p.m_t_r)) * G / (i < 2 ? p.c_f : p.c_r);
  }
  p.spring_j0[0] = suspension_map(0.0, 0.0, p.kinematic_travel, p.kin_front.control, p.kin_front.spring).dq;
  p.spring_j0[1] = suspension_map(0.0, 0.0, p.kinematic_travel, p.kin_rear.control, p.kin_rear.spring).dq;

  const char * wn[4] = {"front_left", "front_right", "rear_left", "rear_right"};
  for (int i = 0; i < 4; ++i) p.tire[i] = Mf62Params::from_map(m, vd + "z.tire_model." + wn[i] + ".");
  p.vertical_front = Mf62Vertical::load(m, ti + "mf62_vertical.front.");
  p.vertical_rear = Mf62Vertical::load(m, ti + "mf62_vertical.rear.");
  p.low_load_boundary = m.get(ti + "low_load_continuation.boundary_N");
  p.load_memory_fraction = m.get(ti + "load_memory.fraction");
  p.load_memory_build_tau = m.get(ti + "load_memory.build_tau_s");
  p.load_memory_release_tau = m.get(ti + "load_memory.release_tau_s");
  p.relax_long_length = m.get(ti + "longitudinal_relaxation_length_m");
  p.relax_long_recovery_front = m.get(ti + "relaxation.longitudinal.recovery_length_m.front");
  p.relax_long_recovery_rear = m.get(ti + "relaxation.longitudinal.recovery_length_m.rear");
  p.relax_long_gate_width = m.get(ti + "relaxation.longitudinal.recovery_gate_width");
  p.relax_long_vmin = m.get(ti + "relaxation.longitudinal.min_speed_mps");
  p.relax_long_vmax = m.get(ti + "relaxation.longitudinal.max_speed_mps");
  p.relax_lat_length = m.get(ti + "relaxation.lateral.length_m");
  p.relax_lat_vmin = m.get(ti + "relaxation.lateral.min_speed_mps");
  p.relax_lat_vmax = m.get(ti + "relaxation.lateral.max_speed_mps");
  p.c_rr = m.get(ti + "rolling_resistance_coefficient");
  {
    const auto sp = m.vec(ti + "radial_lookup.grid.speed_mps"), pr = m.vec(ti + "radial_lookup.grid.pressure_gauge_Pa"),
               ld = m.vec(ti + "radial_lookup.grid.load_N");
    if (sp.size() != 3 || pr.size() != 4 || ld.size() != 8) throw std::invalid_argument("flagship_ad: radial grid");
    std::copy(sp.begin(), sp.end(), p.radial_speeds.begin());
    std::copy(pr.begin(), pr.end(), p.radial_pressures.begin());
    std::copy(ld.begin(), ld.end(), p.radial_loads.begin());
    p.radial_front = m.vec(ti + "radial_lookup.grid.stiffness_Npm.front");
    p.radial_rear = m.vec(ti + "radial_lookup.grid.stiffness_Npm.rear");
  }
  p.radial_softening_fraction = m.get(ti + "radial_lookup.softening_fraction");
  p.radial_force_reference_f = m.get(ti + "radial_lookup.force_reference_N.front");
  p.radial_force_reference_r = m.get(ti + "radial_lookup.force_reference_N.rear");

  p.air_density = m.get(ae + "air_density_kgpm3"), p.A = m.get(ae + "A_m2"), p.c_d = m.get(ae + "c_d");
  p.c_l = m.get(ae + "c_l"), p.d_aero_center_cog = m.get(ae + "d_aero_center_cog_m");
  p.cl_speed = m.vec(ae + "c_l_velocity_scaling.vel_mps"), p.cl_delta = m.vec(ae + "c_l_velocity_scaling.delta_c_l");
  p.center_pitch = m.vec(ae + "pitch_aero_center_translation.pitch_rad");
  p.center_shift = m.vec(ae + "pitch_aero_center_translation.aero_center_translation_m");
  if (p.cl_speed.size() != p.cl_delta.size() || p.center_pitch.size() != p.center_shift.size() || p.cl_speed.empty() ||
      p.center_pitch.empty())
    throw std::invalid_argument("flagship_ad: aero tables");
  const std::string at = ae + "attitude_map.";
  if (m.get(at + "enabled") < 0.5) {
    // attitude map off: lift and balance independent of the attitude (the gains zero, the map's geometry unused)
    p.att_lift_gain = p.att_center_gain = p.att_unsteady_gain = p.att_reference_z = 0.0;
    p.att_wheelbase = 1.0, p.att_front_distance = 0.5, p.att_minimum_speed = 1.0;
    p.att_lift_front_gradient = p.att_lift_rear_gradient = 0.0;
    p.att_balance_front_gradient = p.att_balance_rear_gradient = 0.0;
    p.att_lift_delta_min = p.att_balance_delta_min = -1.0, p.att_lift_delta_max = p.att_balance_delta_max = 1.0;
  } else {
    p.att_lift_gain = m.get(at + "lift_gain"), p.att_center_gain = m.get(at + "center_gain");
    p.att_unsteady_gain = m.get(at + "unsteady_gain"), p.att_reference_z = m.get(at + "reference_z_m");
    p.att_wheelbase = m.get(at + "wheelbase_m"), p.att_front_distance = m.get(at + "front_distance_m");
    p.att_lift_front_gradient = m.get(at + "lift_front_gradient_per_m");
    p.att_lift_rear_gradient = m.get(at + "lift_rear_gradient_per_m");
    p.att_balance_front_gradient = m.get(at + "balance_front_gradient_per_m");
    p.att_balance_rear_gradient = m.get(at + "balance_rear_gradient_per_m");
    p.att_lift_delta_min = m.get(at + "lift_delta_min"), p.att_lift_delta_max = m.get(at + "lift_delta_max");
    p.att_balance_delta_min = m.get(at + "balance_delta_min"), p.att_balance_delta_max = m.get(at + "balance_delta_max");
    p.att_minimum_speed = m.get(at + "minimum_speed_mps");
  }

  const std::string sa = "steering_actuator.";
  p.steer_omega = 2.0 * M_PI * m.get(sa + "natural_frequency_hz"), p.steer_damping = m.get(sa + "damping_ratio");
  const double rate = m.get(sa + "angle_rate_max_radps"), rise = m.get(sa + "angle_rate_rise_max_radps"),
               fall = m.get(sa + "angle_rate_fall_max_radps");
  p.steer_rate_rise = rise == -1.0 ? rate : rise, p.steer_rate_fall = fall == -1.0 ? rate : fall;
  p.steer_angle_max = m.get(sa + "angle_max_rad"), p.steer_offset = m.get(sa + "static_offset_rad");

  p.I_engine = m.get(dt + "I_engine_kgm2"), p.I_wheel_front = m.get(dt + "I_wheel_front_kgm2");
  p.I_wheel_rear = m.get(dt + "I_wheel_rear_kgm2"), p.transmission_ratio = m.get(dt + "transmission_ratio");
  p.drivetrain_efficiency = m.get(dt + "drivetrain_efficiency");
  p.LSD_lock_drive = m.get(dt + "LSD_lock_drive"), p.LSD_lock_coast = m.get(dt + "LSD_lock_coast");
  p.LSD_preload = m.get(dt + "LSD_preload");
  {
    const std::string & model = m.str(dt + "LSD_model");
    if (model == "legacy") {
      p.LSD_model = Params::LsdModel::legacy;
      p.LSD_coast_magnitude = m.get(dt + "LSD_coast_torque_magnitude") > 0.5;
      p.LSD_input_carrier = false;
      p.LSD_static_ratio = 1.0, p.LSD_stick_band = 1.0, p.LSD_stick_tau = 1.0;  // unused by the legacy law
      p.LSD_capacity_tau = 0.0, p.LSD_release_tau = 0.0;
    } else if (model == "stick_slip") {
      p.LSD_model = Params::LsdModel::stick_slip;
      p.LSD_coast_magnitude = false;  // unused: the stick-slip capacity uses |input torque|
      const std::string & input = m.str(dt + "LSD_input_torque");
      if (input != "carrier" && input != "transmission")
        throw std::invalid_argument("flagship_ad: drivetrain.LSD_input_torque " + input);
      p.LSD_input_carrier = input == "carrier";
      p.LSD_static_ratio = m.get(dt + "LSD_static_ratio"), p.LSD_stick_band = m.get(dt + "LSD_stick_band_radps");
      p.LSD_stick_tau = m.get(dt + "LSD_stick_time_constant_s");
      p.LSD_capacity_tau = m.get(dt + "LSD_capacity_time_constant_s");
      p.LSD_release_tau = m.get(dt + "LSD_capacity_release_time_constant_s");
      if (!(p.LSD_preload >= 0.0) || !(p.LSD_lock_drive >= 0.0) || !(p.LSD_lock_coast >= 0.0) ||
          !(p.LSD_static_ratio >= 1.0) || !(p.LSD_stick_band > 0.0) || !(p.LSD_stick_tau > 0.0) ||
          !(p.LSD_capacity_tau >= 0.0) || p.LSD_release_tau == 0.0 || !std::isfinite(p.LSD_release_tau))
        throw std::invalid_argument("flagship_ad: invalid stick_slip LSD parameters");
      if (p.LSD_release_tau < 0.0) p.LSD_release_tau = p.LSD_capacity_tau;  // < 0: as the build-up
    } else {
      throw std::invalid_argument("flagship_ad: drivetrain.LSD_model " + model);
    }
  }
  p.T_engine_torque = m.get(dt + "T_PT1_Engine_Torque");
  p.T_omega_engine_decoupled = m.get(dt + "T_PT1_omega_engine_decoupled");
  p.gear_pt2_omega = m.get(dt + "gear_shift_pt2.omega_radps"), p.gear_pt2_damping = m.get(dt + "gear_shift_pt2.damping");
  if (!(p.gear_pt2_omega > 0.0)) throw std::invalid_argument("flagship_ad: PT2 gear shift required");
  p.clutch_engagement_start = m.get(dt + "clutch_engagement_start_radps");
  p.clutch_slope = m.get(dt + "clutch_max_torque_slope_Nm_p_radps");
  p.engine_decoupled_max_omega = m.get(dt + "engine_decoupled_max_omega_engine_radps");
  p.engine_decoupled_scale_max_omega = m.get(dt + "engine_decoupled_scale_max_omega_engine_radps");
  p.engine_decoupled_torque_scale = m.get(dt + "engine_decoupled_torque_scale");
  p.low_speed_inertia_scale = m.get(dt + "low_speed_inertia.scale");
  p.low_speed_inertia_omega = m.get(dt + "low_speed_inertia.omega_radps");
  p.brake_moment_per_Pa = 0.25 * std::pow(m.get(dt + "d_BrakeActuatorBoreFrRe_m"), 2) * M_PI *
                          m.get(dt + "r_BrakePadsMeanLeverFrRe_m") * m.vec(dt + "brake_friction_coeff")[0];
  p.gear_table = m.vec(dt + "gear_table");

  EngineMaps & e = p.engine;
  e.boost_thr = m.vec(em + "boost.throttle_knots_pct"), e.boost_rpm = m.vec(em + "boost.rpm_knots");
  e.capacity = m.vec(em + "boost.capacity_kPa"), e.aim = m.vec(em + "boost.aim_kPa");
  e.aim_p2p = m.vec(em + "boost.aim_p2p_kPa"), e.aim_min_rpm = m.get(em + "boost.aim_min_rpm");
  e.aim_offset = m.get(em + "boost.aim_offset_kPa");
  const std::string bd = em + "boost.dynamics.";
  e.capacity_rpm_exponent = m.get(bd + "capacity_rpm_exponent"), e.cut_depth_down = m.get(bd + "cut_depth_down");
  e.cut_depth_up = m.get(bd + "cut_depth_up"), e.cut_extend_s = m.get(bd + "cut_extend_s");
  e.cut_hold_rise_time_s = m.get(bd + "cut_hold_rise_time_s"), e.demand_filter_time_s = m.get(bd + "demand_filter_time_s");
  e.integral_clamp_time_s = m.get(bd + "integral_clamp_time_s"), e.integral_min = m.get(bd + "integral_min_kPa");
  e.k_integral = m.get(bd + "k_integral_1ps"), e.k_proportional = m.get(bd + "k_proportional");
  e.p2p_capacity_gain = m.get(bd + "p2p_capacity_gain"), e.plenum_gain = m.get(bd + "plenum_gain_kPa");
  e.plenum_throttle_scale = m.get(bd + "plenum_throttle_scale_pct"), e.spool_feedback = m.get(bd + "spool_feedback");
  e.spool_rpm_slope = m.get(bd + "spool_rpm_slope"), e.tau_deficit = m.get(bd + "tau_deficit_s");
  e.tau_pressure = m.get(bd + "tau_pressure_s"), e.tau_spool_fall = m.get(bd + "tau_spool_fall_s");
  e.tau_spool_rise = m.get(bd + "tau_spool_rise_s"), e.tau_spool_second = m.get(bd + "tau_spool_second_s");
  e.wastegate_feedforward = m.get(bd + "wastegate_feedforward");
  e.rpm_reference = m.get(bd + "rpm_reference_rpm"), e.pressure_min = m.get(bd + "pressure_min_kPa");
  e.pressure_max = m.get(bd + "pressure_max_kPa");
  e.capacity_extrapolation_rpm = m.get(bd + "capacity_extrapolation_rpm");
  e.capacity_throttle_start = m.get(bd + "capacity_extrapolation_throttle_start_pct");
  e.capacity_throttle_end = m.get(bd + "capacity_extrapolation_throttle_end_pct");
  e.torque_rpm = m.vec(em + "torque.rpm_knots"), e.torque_thr = m.vec(em + "torque.throttle_knots_pct");
  e.torque_boost = m.vec(em + "torque.boost_knots_kPa"), e.part = m.vec(em + "torque.part_Nm");
  e.part_boost = m.vec(em + "torque.part_boost_Nm_per_kPa"), e.wot = m.vec(em + "torque.wot_Nm");
  e.fuel_cut_torque = m.vec(em + "torque.fuel_cut_Nm"), e.rev_limit_rpm = m.get(em + "torque.rev_limit_rpm");
  e.wot_blend_start = m.get(em + "torque.wot_blend_start_pct"), e.wot_blend_end = m.get(em + "torque.wot_blend_end_pct");
  e.fuel_cut_delay_s = m.get(em + "torque.fuel_cut.delay_s"), e.fuel_cut_rpm_min = m.get(em + "torque.fuel_cut.rpm_min");
  e.fuel_cut_throttle_max = m.get(em + "torque.fuel_cut.throttle_max_pct");
  e.fuel_cut_timer_reset_s = m.get(em + "torque.fuel_cut.timer_reset_time_s");
  e.shift_cut_up_start = m.get(em + "shift_cut.up_start_s"), e.shift_cut_up_end = m.get(em + "shift_cut.up_end_s");
  e.shift_cut_down_start = m.get(em + "shift_cut.down_start_s");
  e.shift_cut_down_end = m.get(em + "shift_cut.down_end_s"), e.shift_cut_drag_scale = m.get(em + "shift_cut.drag_scale");
  e.shift_inertia_scale = m.get(em + "shift_cut.inertia_scale");
  e.launch_thr = m.vec(em + "launch.throttle_knots_pct"), e.launch_rpm = m.vec(em + "launch.engine_speed_rpm");

  // tire preload compression: compliance of the corner weight at speed 0 and the reference pressure
  for (int j = 0; j < 4; ++j) {
    const double f = p.corner_weights[j] * G, gauge = p.inflation_reference[j] - p.atmosphere;
    // GenericRadialCompliance at (rear, v 0, gauge): 2 x 8-point Gauss-Legendre per 1000 N panel
    static constexpr double xg[8] = {-.9602898564975363, -.7966664774136267, -.5255324099163290, -.1834346424956498,
                                     .1834346424956498,  .5255324099163290,  .7966664774136267,  .9602898564975363};
    static constexpr double wg[8] = {.1012285362903763, .2223810344533745, .3137066458778873, .3626837833783620,
                                     .3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763};
    auto integral = [&](double a, double b) {
      const double width = (b - a) / 2., half = width / 2.;
      double v = 0.;
      for (int panel = 0; panel < 2; ++panel)
        for (int k = 0; k < 8; ++k)
          v += half * wg[k] / detail::radial_stiffness(p, j >= 2, 0.0, gauge, a + (panel + .5) * width + half * xg[k]);
      return v;
    };
    double rho = 0.;
    const int full = std::min(8, static_cast<int>(f / 1000.));
    for (int k = 0; k < full; ++k) rho += integral(1000. * k, 1000. * (k + 1));
    p.radial_nominal_compression[j] = rho + integral(1000. * full, f);
  }
  for (int axle = 0; axle < 2; ++axle) {
    const int i = 2 * axle;
    if (p.inflation[i] != p.inflation[i + 1]) throw std::invalid_argument("flagship_ad: axle pressures differ");
    const double gauge = p.inflation[i] - p.atmosphere;
    static constexpr double xg[8] = {-.9602898564975363, -.7966664774136267, -.5255324099163290, -.1834346424956498,
                                     .1834346424956498,  .5255324099163290,  .7966664774136267,  .9602898564975363};
    static constexpr double wg[8] = {.1012285362903763, .2223810344533745, .3137066458778873, .3626837833783620,
                                     .3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763};
    for (int panel = 0; panel < 8; ++panel)
      for (int half_panel = 0; half_panel < 2; ++half_panel)
        for (int k = 0; k < 8; ++k) {
          const double a = 1000. * panel, width = 500., half = 250.;
          const double f = a + (half_panel + .5) * width + half * xg[k];
          RadialNode & n = p.radial_nodes[axle][(panel * 2 + half_panel) * 8 + k];
          n.w = half * wg[k];
          detail::radial_knots(p, axle == 1, gauge, f, n.y, n.d);
        }
  }
  return p;
}

namespace detail
{
/// GenericRadialLookup::endpoint.
inline double radial_endpoint(double a, double b)
{
  const double d = (3. * a - b) / 2.;
  if (d * a <= 0.) return 0.;
  if (a * b < 0. && std::abs(d) > 3. * std::abs(a)) return 3. * a;
  return d;
}
/// GenericRadialLookup::interval.
template <size_t N>
inline int radial_interval(const std::array<double, N> & x, double value)
{
  return std::clamp(int(std::upper_bound(x.begin(), x.end(), value) - x.begin()) - 1, 0, int(N) - 2);
}
/// Speed-spline knot values and tangents of the stiffness at (pressure, load).
inline void radial_knots(const Params & p, bool rear, double gauge, double load, double * y, double * d)
{
  const auto & a = rear ? p.radial_rear : p.radial_front;
  const int ip = radial_interval(p.radial_pressures, gauge), n = radial_interval(p.radial_loads, load);
  const double wp = (gauge - p.radial_pressures[ip]) / (p.radial_pressures[ip + 1] - p.radial_pressures[ip]);
  const double wn = (load - p.radial_loads[n]) / (p.radial_loads[n + 1] - p.radial_loads[n]);
  for (int v = 0; v < 3; ++v) {
    auto at = [&](int pi, int fi) { return a[(v * 4 + pi) * 8 + fi]; };
    const double low = at(ip, n) + wn * (at(ip, n + 1) - at(ip, n));
    const double high = at(ip + 1, n) + wn * (at(ip + 1, n + 1) - at(ip + 1, n));
    y[v] = low + wp * (high - low);
  }
  const auto & s = p.radial_speeds;
  const double h = s[1] - s[0], sa = (y[1] - y[0]) / h, sb = (y[2] - y[1]) / h;
  d[0] = radial_endpoint(sa, sb), d[1] = sa * sb <= 0. ? 0. : 2. * sa * sb / (sa + sb), d[2] = radial_endpoint(sb, sa);
}
inline double radial_stiffness(const Params & p, bool rear, double speed, double gauge, double load)
{
  const auto & a = rear ? p.radial_rear : p.radial_front;
  const int ip = radial_interval(p.radial_pressures, gauge), n = radial_interval(p.radial_loads, load);
  const double wp = (gauge - p.radial_pressures[ip]) / (p.radial_pressures[ip + 1] - p.radial_pressures[ip]);
  const double wn = (load - p.radial_loads[n]) / (p.radial_loads[n + 1] - p.radial_loads[n]);
  std::array<double, 3> y{};
  for (int v = 0; v < 3; ++v) {
    auto at = [&](int pi, int fi) { return a[(v * 4 + pi) * 8 + fi]; };
    const double low = at(ip, n) + wn * (at(ip, n + 1) - at(ip, n));
    const double high = at(ip + 1, n) + wn * (at(ip + 1, n + 1) - at(ip + 1, n));
    y[v] = low + wp * (high - low);
  }
  const auto & s = p.radial_speeds;
  const double h = s[1] - s[0], sa = (y[1] - y[0]) / h, sb = (y[2] - y[1]) / h;
  const double d[3] = {radial_endpoint(sa, sb), sa * sb <= 0. ? 0. : 2. * sa * sb / (sa + sb), radial_endpoint(sb, sa)};
  const double x = std::abs(speed);
  if (x <= s[0]) return y[0] + d[0] * (x - s[0]);
  if (x >= s[2]) return y[2] + d[2] * (x - s[2]);
  const int j = x < s[1] ? 0 : 1;
  const double t = (x - s[j]) / h, t2 = t * t, t3 = t2 * t;
  return (2 * t3 - 3 * t2 + 1) * y[j] + (t3 - 2 * t2 + t) * h * d[j] + (-2 * t3 + 3 * t2) * y[j + 1] +
         (t3 - t2) * h * d[j + 1];
}
}  // namespace detail
}  // namespace tam::ocd::flagship_ad
