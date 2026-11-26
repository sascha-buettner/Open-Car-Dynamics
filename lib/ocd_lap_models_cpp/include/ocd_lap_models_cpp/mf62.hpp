// Copyright 2026 TUM Autonomous Motorsport
#pragma once
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

#include "ocd_point_mass_model_cpp/dual2.hpp"

namespace tam::ocd::lap_models
{
using point_mass::Dual2;
using point_mass::value;

/// The coefficients of the MF6.2 force part (FITTYP 62 of ocd_tire_models_cpp MF52).
struct Mf62Coefficients
{
  double FNOMIN{0}, LFZO{1};
  double PCX1{0}, PDX1{0}, PDX2{0}, PDX3{0}, PEX1{0}, PEX2{0}, PEX3{0}, PEX4{0}, PKX1{0}, PKX2{0},
    PKX3{0}, PHX1{0}, PHX2{0}, PVX1{0}, PVX2{0}, PPX1{0}, PPX2{0}, PPX3{0}, PPX4{0};
  double RBX1{0}, RBX2{0}, RBX3{0}, RCX1{0}, REX1{0}, REX2{0}, RHX1{0};
  double PCY1{0}, PDY1{0}, PDY2{0}, PDY3{0}, PEY1{0}, PEY2{0}, PEY3{0}, PEY4{0}, PEY5{0}, PKY1{0},
    PKY2{0}, PKY3{0}, PKY4{0}, PKY5{0}, PKY6{0}, PKY7{0}, PHY1{0}, PHY2{0}, PVY1{0}, PVY2{0},
    PVY3{0}, PVY4{0}, PPY1{0}, PPY2{0}, PPY3{0}, PPY4{0}, PPY5{0};
  double RBY1{0}, RBY2{0}, RBY3{0}, RBY4{0}, RCY1{0}, REY1{0}, REY2{0}, RHY1{0}, RHY2{0}, RVY1{0},
    RVY2{0}, RVY3{0}, RVY4{0}, RVY5{0}, RVY6{0};
  double LCX{1}, LMUX{1}, LEX{1}, LKX{1}, LHX{1}, LVX{1}, LXAL{1};
  double LCY{1}, LMUY{1}, LEY{1}, LKY{1}, LKYC{1}, LHY{1}, LVY{1}, LYKA{1}, LVYKA{1};

  /// name -> member of every coefficient
  std::map<std::string, double *> fields();
  /// From name -> value entries '<prefix><NAME>' (e.g. the simulator's
  /// 'vehicle_dynamics_double_track.z.tire_model.front_left.'); missing names keep their default.
  static Mf62Coefficients from_map(
    const std::map<std::string, double> & values, const std::string & prefix);
};

/// MF6.2 tire forces in the simulator's conventions (MF52::evaluate62): slip angle alpha (the
/// tire evaluates tan(-alpha)), longitudinal slip kappa, load Fz > 0, camber gamma, relative
/// inflation pressure dp. Returns the longitudinal and lateral force of the tire frame.
template <class T>
void mf62_forces(
  const Mf62Coefficients & p, const T & Fz, const T & alpha, const T & kappa, const T & gamma,
  double dp, T & Fx, T & Fy)
{
  using std::atan;
  using std::cos;
  using std::exp;
  using std::fabs;
  using std::sin;
  using std::tan;
  auto sgn = [](double x) { return std::copysign(1.0, x); };
  auto safe = [&](const T & x) { return x + 1e-6 * sgn(value(x)); };
  auto min1 = [](const T & x) { return value(x) > 1.0 ? T(1.0) : x; };
  auto mf = [](const T & B, const T & C, const T & E, const T & x) {
    const T bx = B * x;
    return sin(C * atan(bx - E * (bx - atan(bx))));
  };
  auto weight = [&](const T & B, double C, const T & E, const T & x, const T & shift) {
    const T bxs = B * (x + shift), bs = B * shift;
    return cos(C * atan(bxs - E * (bxs - atan(bxs)))) / safe(cos(C * atan(bs - E * (bs - atan(bs)))));
  };

  const double F0 = p.LFZO * p.FNOMIN;
  const T d = (Fz - F0) / F0;
  const T a = tan(-alpha);
  const T gs = sin(gamma);
  const T & k = kappa;

  // longitudinal, pure and combined slip
  const T Kx = Fz * (p.PKX1 + p.PKX2 * d) * exp(p.PKX3 * d) * (1. + p.PPX1 * dp + p.PPX2 * dp * dp) *
               p.LKX;
  const double Cx = p.PCX1 * p.LCX;
  const T Dx = (p.PDX1 + p.PDX2 * d) * (1. + p.PPX3 * dp + p.PPX4 * dp * dp) *
               (1. - p.PDX3 * gamma * gamma) * p.LMUX * Fz;
  const T kx = k + (p.PHX1 + p.PHX2 * d) * p.LHX;
  const T Ex = min1((p.PEX1 + p.PEX2 * d + p.PEX3 * d * d) * (1. - p.PEX4 * sgn(value(kx))) * p.LEX);
  const T fx0 = Dx * mf(Kx / safe(Cx * Dx), T(Cx), Ex, kx) + Fz * (p.PVX1 + p.PVX2 * d) * p.LVX * p.LMUX;
  const T Gx = weight(
    (p.RBX1 + p.RBX3 * gs * gs) * cos(atan(p.RBX2 * k)) * p.LXAL, p.RCX1, min1(p.REX1 + p.REX2 * d), a,
    T(p.RHX1));
  Fx = Gx * fx0;

  // lateral, pure (with camber) and combined slip
  const T K = p.PKY1 * F0 * (1. + p.PPY1 * dp) * (1. - p.PKY3 * fabs(gs)) *
              sin(p.PKY4 * atan(Fz / ((p.PKY2 + p.PKY5 * gs * gs) * F0 * (1. + p.PPY2 * dp)))) * p.LKY;
  const T Kcam = Fz * (p.PKY6 + p.PKY7 * d) * (1. + p.PPY5 * dp) * p.LKYC;
  const T svg = Fz * (p.PVY3 + p.PVY4 * d) * gs * p.LKYC * p.LMUY;
  const T sv = Fz * (p.PVY1 + p.PVY2 * d) * p.LVY * p.LMUY + svg;
  const T sh = (p.PHY1 + p.PHY2 * d) * p.LHY + (Kcam * gs - svg) / safe(K);
  const T ay = a + sh;
  const double C = p.PCY1 * p.LCY;
  const T mu = (p.PDY1 + p.PDY2 * d) * (1. + p.PPY3 * dp + p.PPY4 * dp * dp) * (1. - p.PDY3 * gs * gs) *
               p.LMUY;
  const T D = mu * Fz;
  const T B = K / safe(C * D);
  const T E = min1(
    (p.PEY1 + p.PEY2 * d) * (1. + p.PEY5 * gs * gs - (p.PEY3 + p.PEY4 * gs) * sgn(value(ay))) * p.LEY);
  const T fy0 = D * mf(B, T(C), E, ay) + sv;
  const T Gy = weight(
    (p.RBY1 + p.RBY4 * gs * gs) * cos(atan(p.RBY2 * (a - p.RBY3))) * p.LYKA, p.RCY1,
    min1(p.REY1 + p.REY2 * d), k, p.RHY1 + p.RHY2 * d);
  const T svyk = mu * Fz * (p.RVY1 + p.RVY2 * d + p.RVY3 * gs) * cos(atan(p.RVY4 * a)) *
                 sin(p.RVY5 * atan(p.RVY6 * k)) * p.LVYKA;
  Fy = Gy * fy0 + svyk;
}

/// Local exact derivatives of both forces in (Fz, alpha, kappa, gamma) (one Dual2<4> pass).
struct Mf62Local
{
  static constexpr int M = 4;
  static constexpr int nh = M * (M + 1) / 2;
  double Fx{0}, Fy{0};
  std::array<double, M> gx{}, gy{};
  std::array<double, nh> hx{}, hy{};
};

inline Mf62Local mf62_local(
  const Mf62Coefficients & p, double Fz, double alpha, double kappa, double gamma, double dp)
{
  using D4 = Dual2<4>;
  const D4 z[4] = {D4::variable(Fz, 0), D4::variable(alpha, 1), D4::variable(kappa, 2),
                   D4::variable(gamma, 3)};
  D4 fx, fy;
  mf62_forces(p, z[0], z[1], z[2], z[3], dp, fx, fy);
  Mf62Local r;
  r.Fx = fx.v, r.Fy = fy.v, r.gx = fx.g, r.gy = fy.g, r.hx = fx.h, r.hy = fy.h;
  return r;
}

/// Forces of any scalar type: double directly, Dual2<N> through the local pass and chain_n.
inline void mf62_eval(
  const Mf62Coefficients & p, double Fz, double alpha, double kappa, double gamma, double dp,
  double & Fx, double & Fy)
{
  mf62_forces(p, Fz, alpha, kappa, gamma, dp, Fx, Fy);
}
template <int N>
void mf62_eval(
  const Mf62Coefficients & p, const Dual2<N> & Fz, const Dual2<N> & alpha, const Dual2<N> & kappa,
  const Dual2<N> & gamma, double dp, Dual2<N> & Fx, Dual2<N> & Fy)
{
  const Mf62Local l = mf62_local(p, Fz.v, alpha.v, kappa.v, gamma.v, dp);
  const Dual2<N> in[4] = {Fz, alpha, kappa, gamma};
  Fx = point_mass::chain_n<N, 4>(in, l.Fx, l.gx.data(), l.hx.data());
  Fy = point_mass::chain_n<N, 4>(in, l.Fy, l.gy.data(), l.hy.data());
}

inline std::map<std::string, double *> Mf62Coefficients::fields()
{
  Mf62Coefficients & c = *this;
  return {
#define MF62_FIELD(name) {#name, &c.name}
    MF62_FIELD(FNOMIN), MF62_FIELD(LFZO),
    MF62_FIELD(PCX1), MF62_FIELD(PDX1), MF62_FIELD(PDX2), MF62_FIELD(PDX3), MF62_FIELD(PEX1),
    MF62_FIELD(PEX2), MF62_FIELD(PEX3), MF62_FIELD(PEX4), MF62_FIELD(PKX1), MF62_FIELD(PKX2),
    MF62_FIELD(PKX3), MF62_FIELD(PHX1), MF62_FIELD(PHX2), MF62_FIELD(PVX1), MF62_FIELD(PVX2),
    MF62_FIELD(PPX1), MF62_FIELD(PPX2), MF62_FIELD(PPX3), MF62_FIELD(PPX4),
    MF62_FIELD(RBX1), MF62_FIELD(RBX2), MF62_FIELD(RBX3), MF62_FIELD(RCX1), MF62_FIELD(REX1),
    MF62_FIELD(REX2), MF62_FIELD(RHX1),
    MF62_FIELD(PCY1), MF62_FIELD(PDY1), MF62_FIELD(PDY2), MF62_FIELD(PDY3), MF62_FIELD(PEY1),
    MF62_FIELD(PEY2), MF62_FIELD(PEY3), MF62_FIELD(PEY4), MF62_FIELD(PEY5), MF62_FIELD(PKY1),
    MF62_FIELD(PKY2), MF62_FIELD(PKY3), MF62_FIELD(PKY4), MF62_FIELD(PKY5), MF62_FIELD(PKY6),
    MF62_FIELD(PKY7), MF62_FIELD(PHY1), MF62_FIELD(PHY2), MF62_FIELD(PVY1), MF62_FIELD(PVY2),
    MF62_FIELD(PVY3), MF62_FIELD(PVY4), MF62_FIELD(PPY1), MF62_FIELD(PPY2), MF62_FIELD(PPY3),
    MF62_FIELD(PPY4), MF62_FIELD(PPY5),
    MF62_FIELD(RBY1), MF62_FIELD(RBY2), MF62_FIELD(RBY3), MF62_FIELD(RBY4), MF62_FIELD(RCY1),
    MF62_FIELD(REY1), MF62_FIELD(REY2), MF62_FIELD(RHY1), MF62_FIELD(RHY2), MF62_FIELD(RVY1),
    MF62_FIELD(RVY2), MF62_FIELD(RVY3), MF62_FIELD(RVY4), MF62_FIELD(RVY5), MF62_FIELD(RVY6),
    MF62_FIELD(LCX), MF62_FIELD(LMUX), MF62_FIELD(LEX), MF62_FIELD(LKX), MF62_FIELD(LHX),
    MF62_FIELD(LVX), MF62_FIELD(LXAL), MF62_FIELD(LCY), MF62_FIELD(LMUY), MF62_FIELD(LEY),
    MF62_FIELD(LKY), MF62_FIELD(LKYC), MF62_FIELD(LHY), MF62_FIELD(LVY), MF62_FIELD(LYKA),
    MF62_FIELD(LVYKA),
#undef MF62_FIELD
  };
}

inline Mf62Coefficients Mf62Coefficients::from_map(
  const std::map<std::string, double> & values, const std::string & prefix)
{
  Mf62Coefficients c;
  for (const auto & [name, field] : c.fields()) {
    const auto it = values.find(prefix + name);
    if (it != values.end()) *field = it->second;
  }
  if (!(c.FNOMIN > 0.0)) throw std::invalid_argument("Mf62Coefficients: FNOMIN missing under " + prefix);
  return c;
}

}  // namespace tam::ocd::lap_models
