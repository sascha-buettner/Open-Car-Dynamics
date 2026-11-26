// Copyright 2026 TUM Autonomous Motorsport
#pragma once
// MF6.2 steady combined-slip forces and moments as the simulator evaluates them (ocd_tire_models_cpp MF52::evaluate62,
// FITTYP 62, no turn slip), templated on the scalar type; the non-smooth operations through Kinks.

#include <string>

#include "ocd_flagship_ad_cpp/common.hpp"

namespace tam::ocd::flagship_ad
{
/// MF6.2 coefficients of one wheel (the simulator's z.tire_model.<wheel>.* parameters).
struct Mf62Params
{
  double FITTYP{0.0}, FNOMIN{0.0}, FZMIN{0.0}, LCX{0.0}, LCY{0.0}, LEX{0.0};
  double LEY{0.0}, LFZO{0.0}, LGAX{0.0}, LGAY{0.0}, LGAZ{0.0}, LGYR{0.0};
  double LHX{0.0}, LHY{0.0}, LKX{0.0}, LKY{0.0}, LKYC{0.0}, LKYG{0.0};
  double LKZC{0.0}, LMUX{0.0}, LMUY{0.0}, LMX{0.0}, LMY{0.0}, LRES{0.0};
  double LS{0.0}, LSGAL{0.0}, LSGKP{0.0}, LTR{0.0}, LVMX{0.0}, LVX{0.0};
  double LVY{0.0}, LVYKA{0.0}, LXAL{0.0}, LYKA{0.0}, NOMPRES{0.0}, PCX1{0.0};
  double PCY1{0.0}, PDX1{0.0}, PDX2{0.0}, PDX3{0.0}, PDY1{0.0}, PDY2{0.0};
  double PDY3{0.0}, PEX1{0.0}, PEX2{0.0}, PEX3{0.0}, PEX4{0.0}, PEY1{0.0};
  double PEY2{0.0}, PEY3{0.0}, PEY4{0.0}, PEY5{0.0}, PHX1{0.0}, PHX2{0.0};
  double PHY1{0.0}, PHY2{0.0}, PHY3{0.0}, PKX1{0.0}, PKX2{0.0}, PKX3{0.0};
  double PKY1{0.0}, PKY2{0.0}, PKY3{0.0}, PKY4{0.0}, PKY5{0.0}, PKY6{0.0};
  double PKY7{0.0}, PPMX1{0.0}, PPX1{0.0}, PPX2{0.0}, PPX3{0.0}, PPX4{0.0};
  double PPY1{0.0}, PPY2{0.0}, PPY3{0.0}, PPY4{0.0}, PPY5{0.0}, PPZ1{0.0};
  double PPZ2{0.0}, PTX1{0.0}, PTX2{0.0}, PTX3{0.0}, PTY1{0.0}, PTY2{0.0};
  double PVX1{0.0}, PVX2{0.0}, PVY1{0.0}, PVY2{0.0}, PVY3{0.0}, PVY4{0.0};
  double QBZ1{0.0}, QBZ10{0.0}, QBZ2{0.0}, QBZ3{0.0}, QBZ4{0.0}, QBZ5{0.0};
  double QBZ9{0.0}, QCZ1{0.0}, QDZ1{0.0}, QDZ10{0.0}, QDZ11{0.0}, QDZ2{0.0};
  double QDZ3{0.0}, QDZ4{0.0}, QDZ6{0.0}, QDZ7{0.0}, QDZ8{0.0}, QDZ9{0.0};
  double QEZ1{0.0}, QEZ2{0.0}, QEZ3{0.0}, QEZ4{0.0}, QEZ5{0.0}, QHZ1{0.0};
  double QHZ2{0.0}, QHZ3{0.0}, QHZ4{0.0}, QSX1{0.0}, QSX10{0.0}, QSX11{0.0};
  double QSX12{0.0}, QSX13{0.0}, QSX14{0.0}, QSX2{0.0}, QSX3{0.0}, QSX4{0.0};
  double QSX5{0.0}, QSX6{0.0}, QSX7{0.0}, QSX8{0.0}, QSX9{0.0}, RBX1{0.0};
  double RBX2{0.0}, RBX3{0.0}, RBY1{0.0}, RBY2{0.0}, RBY3{0.0}, RBY4{0.0};
  double RCX1{0.0}, RCY1{0.0}, REX1{0.0}, REX2{0.0}, REY1{0.0}, REY2{0.0};
  double RHX1{0.0}, RHY1{0.0}, RHY2{0.0}, RVY1{0.0}, RVY2{0.0}, RVY3{0.0};
  double RVY4{0.0}, RVY5{0.0}, RVY6{0.0}, SSZ1{0.0}, SSZ2{0.0}, SSZ3{0.0};
  double SSZ4{0.0}, UNLOADED_RADIUS{0.0};

  static Mf62Params from_map(const ParamMap & m, const std::string & prefix)
  {
    Mf62Params p;
    p.FITTYP = m.get(prefix + "FITTYP");
    p.FNOMIN = m.get(prefix + "FNOMIN");
    p.FZMIN = m.get(prefix + "FZMIN");
    p.LCX = m.get(prefix + "LCX");
    p.LCY = m.get(prefix + "LCY");
    p.LEX = m.get(prefix + "LEX");
    p.LEY = m.get(prefix + "LEY");
    p.LFZO = m.get(prefix + "LFZO");
    p.LGAX = m.get(prefix + "LGAX");
    p.LGAY = m.get(prefix + "LGAY");
    p.LGAZ = m.get(prefix + "LGAZ");
    p.LGYR = m.get(prefix + "LGYR");
    p.LHX = m.get(prefix + "LHX");
    p.LHY = m.get(prefix + "LHY");
    p.LKX = m.get(prefix + "LKX");
    p.LKY = m.get(prefix + "LKY");
    p.LKYC = m.get(prefix + "LKYC");
    p.LKYG = m.get(prefix + "LKYG");
    p.LKZC = m.get(prefix + "LKZC");
    p.LMUX = m.get(prefix + "LMUX");
    p.LMUY = m.get(prefix + "LMUY");
    p.LMX = m.get(prefix + "LMX");
    p.LMY = m.get(prefix + "LMY");
    p.LRES = m.get(prefix + "LRES");
    p.LS = m.get(prefix + "LS");
    p.LSGAL = m.get(prefix + "LSGAL");
    p.LSGKP = m.get(prefix + "LSGKP");
    p.LTR = m.get(prefix + "LTR");
    p.LVMX = m.get(prefix + "LVMX");
    p.LVX = m.get(prefix + "LVX");
    p.LVY = m.get(prefix + "LVY");
    p.LVYKA = m.get(prefix + "LVYKA");
    p.LXAL = m.get(prefix + "LXAL");
    p.LYKA = m.get(prefix + "LYKA");
    p.NOMPRES = m.get(prefix + "NOMPRES");
    p.PCX1 = m.get(prefix + "PCX1");
    p.PCY1 = m.get(prefix + "PCY1");
    p.PDX1 = m.get(prefix + "PDX1");
    p.PDX2 = m.get(prefix + "PDX2");
    p.PDX3 = m.get(prefix + "PDX3");
    p.PDY1 = m.get(prefix + "PDY1");
    p.PDY2 = m.get(prefix + "PDY2");
    p.PDY3 = m.get(prefix + "PDY3");
    p.PEX1 = m.get(prefix + "PEX1");
    p.PEX2 = m.get(prefix + "PEX2");
    p.PEX3 = m.get(prefix + "PEX3");
    p.PEX4 = m.get(prefix + "PEX4");
    p.PEY1 = m.get(prefix + "PEY1");
    p.PEY2 = m.get(prefix + "PEY2");
    p.PEY3 = m.get(prefix + "PEY3");
    p.PEY4 = m.get(prefix + "PEY4");
    p.PEY5 = m.get(prefix + "PEY5");
    p.PHX1 = m.get(prefix + "PHX1");
    p.PHX2 = m.get(prefix + "PHX2");
    p.PHY1 = m.get(prefix + "PHY1");
    p.PHY2 = m.get(prefix + "PHY2");
    p.PHY3 = m.get(prefix + "PHY3");
    p.PKX1 = m.get(prefix + "PKX1");
    p.PKX2 = m.get(prefix + "PKX2");
    p.PKX3 = m.get(prefix + "PKX3");
    p.PKY1 = m.get(prefix + "PKY1");
    p.PKY2 = m.get(prefix + "PKY2");
    p.PKY3 = m.get(prefix + "PKY3");
    p.PKY4 = m.get(prefix + "PKY4");
    p.PKY5 = m.get(prefix + "PKY5");
    p.PKY6 = m.get(prefix + "PKY6");
    p.PKY7 = m.get(prefix + "PKY7");
    p.PPMX1 = m.get(prefix + "PPMX1");
    p.PPX1 = m.get(prefix + "PPX1");
    p.PPX2 = m.get(prefix + "PPX2");
    p.PPX3 = m.get(prefix + "PPX3");
    p.PPX4 = m.get(prefix + "PPX4");
    p.PPY1 = m.get(prefix + "PPY1");
    p.PPY2 = m.get(prefix + "PPY2");
    p.PPY3 = m.get(prefix + "PPY3");
    p.PPY4 = m.get(prefix + "PPY4");
    p.PPY5 = m.get(prefix + "PPY5");
    p.PPZ1 = m.get(prefix + "PPZ1");
    p.PPZ2 = m.get(prefix + "PPZ2");
    p.PTX1 = m.get(prefix + "PTX1");
    p.PTX2 = m.get(prefix + "PTX2");
    p.PTX3 = m.get(prefix + "PTX3");
    p.PTY1 = m.get(prefix + "PTY1");
    p.PTY2 = m.get(prefix + "PTY2");
    p.PVX1 = m.get(prefix + "PVX1");
    p.PVX2 = m.get(prefix + "PVX2");
    p.PVY1 = m.get(prefix + "PVY1");
    p.PVY2 = m.get(prefix + "PVY2");
    p.PVY3 = m.get(prefix + "PVY3");
    p.PVY4 = m.get(prefix + "PVY4");
    p.QBZ1 = m.get(prefix + "QBZ1");
    p.QBZ10 = m.get(prefix + "QBZ10");
    p.QBZ2 = m.get(prefix + "QBZ2");
    p.QBZ3 = m.get(prefix + "QBZ3");
    p.QBZ4 = m.get(prefix + "QBZ4");
    p.QBZ5 = m.get(prefix + "QBZ5");
    p.QBZ9 = m.get(prefix + "QBZ9");
    p.QCZ1 = m.get(prefix + "QCZ1");
    p.QDZ1 = m.get(prefix + "QDZ1");
    p.QDZ10 = m.get(prefix + "QDZ10");
    p.QDZ11 = m.get(prefix + "QDZ11");
    p.QDZ2 = m.get(prefix + "QDZ2");
    p.QDZ3 = m.get(prefix + "QDZ3");
    p.QDZ4 = m.get(prefix + "QDZ4");
    p.QDZ6 = m.get(prefix + "QDZ6");
    p.QDZ7 = m.get(prefix + "QDZ7");
    p.QDZ8 = m.get(prefix + "QDZ8");
    p.QDZ9 = m.get(prefix + "QDZ9");
    p.QEZ1 = m.get(prefix + "QEZ1");
    p.QEZ2 = m.get(prefix + "QEZ2");
    p.QEZ3 = m.get(prefix + "QEZ3");
    p.QEZ4 = m.get(prefix + "QEZ4");
    p.QEZ5 = m.get(prefix + "QEZ5");
    p.QHZ1 = m.get(prefix + "QHZ1");
    p.QHZ2 = m.get(prefix + "QHZ2");
    p.QHZ3 = m.get(prefix + "QHZ3");
    p.QHZ4 = m.get(prefix + "QHZ4");
    p.QSX1 = m.get(prefix + "QSX1");
    p.QSX10 = m.get(prefix + "QSX10");
    p.QSX11 = m.get(prefix + "QSX11");
    p.QSX12 = m.get(prefix + "QSX12");
    p.QSX13 = m.get(prefix + "QSX13");
    p.QSX14 = m.get(prefix + "QSX14");
    p.QSX2 = m.get(prefix + "QSX2");
    p.QSX3 = m.get(prefix + "QSX3");
    p.QSX4 = m.get(prefix + "QSX4");
    p.QSX5 = m.get(prefix + "QSX5");
    p.QSX6 = m.get(prefix + "QSX6");
    p.QSX7 = m.get(prefix + "QSX7");
    p.QSX8 = m.get(prefix + "QSX8");
    p.QSX9 = m.get(prefix + "QSX9");
    p.RBX1 = m.get(prefix + "RBX1");
    p.RBX2 = m.get(prefix + "RBX2");
    p.RBX3 = m.get(prefix + "RBX3");
    p.RBY1 = m.get(prefix + "RBY1");
    p.RBY2 = m.get(prefix + "RBY2");
    p.RBY3 = m.get(prefix + "RBY3");
    p.RBY4 = m.get(prefix + "RBY4");
    p.RCX1 = m.get(prefix + "RCX1");
    p.RCY1 = m.get(prefix + "RCY1");
    p.REX1 = m.get(prefix + "REX1");
    p.REX2 = m.get(prefix + "REX2");
    p.REY1 = m.get(prefix + "REY1");
    p.REY2 = m.get(prefix + "REY2");
    p.RHX1 = m.get(prefix + "RHX1");
    p.RHY1 = m.get(prefix + "RHY1");
    p.RHY2 = m.get(prefix + "RHY2");
    p.RVY1 = m.get(prefix + "RVY1");
    p.RVY2 = m.get(prefix + "RVY2");
    p.RVY3 = m.get(prefix + "RVY3");
    p.RVY4 = m.get(prefix + "RVY4");
    p.RVY5 = m.get(prefix + "RVY5");
    p.RVY6 = m.get(prefix + "RVY6");
    p.SSZ1 = m.get(prefix + "SSZ1");
    p.SSZ2 = m.get(prefix + "SSZ2");
    p.SSZ3 = m.get(prefix + "SSZ3");
    p.SSZ4 = m.get(prefix + "SSZ4");
    p.UNLOADED_RADIUS = m.get(prefix + "UNLOADED_RADIUS");
    return p;
  }
};

template <class T>
struct TireOut
{
  T Fx{0.0}, Fy{0.0}, Mx{0.0}, Mz{0.0};
};

/// Forces / moments at load F [N] (> 0), slip angle alpha [rad], longitudinal slip kappa, camber gamma [rad] and
/// gauge pressure p [Pa] (the MF's tire frame: right wheels are mirrored by the caller).
template <class T>
TireOut<T> mf62(const Mf62Params & p, const T & F, const T & alpha, const T & kappa, const T & gamma, double pressure,
                const Kinks & kk)
{
  using std::atan;
  using std::cos;
  using std::exp;
  using std::pow;
  using std::sin;
  using std::sqrt;
  using std::tan;
  TireOut<T> out;
  if (value(F) <= 0.0) return out;
  const double F0 = p.LFZO * p.FNOMIN, dp = (pressure - p.NOMPRES) / p.NOMPRES;
  const T d = (F - F0) / F0;
  const T a = tan(T(-alpha)), g = gamma, gs = sin(g), k = kappa;
  auto safe = [&](const T & x) { return x + 1e-6 * sgn(x, kk, 1e-6); };
  auto mf = [](const T & B, const T & C, const T & E, const T & x) {
    return sin(C * atan(B * x - E * (B * x - atan(B * x))));
  };
  auto weight = [&](const T & B, const T & C, const T & E, const T & x, const T & shift) {
    return cos(C * atan(B * (x + shift) - E * (B * (x + shift) - atan(B * (x + shift))))) /
           safe(cos(C * atan(B * shift - E * (B * shift - atan(B * shift)))));
  };
  const T Kx = F * (p.PKX1 + p.PKX2 * d) * exp(p.PKX3 * d) * (1. + p.PPX1 * dp + p.PPX2 * dp * dp) * p.LKX;
  const double Cx = p.PCX1 * p.LCX;
  const T Dx = (p.PDX1 + p.PDX2 * d) * (1. + p.PPX3 * dp + p.PPX4 * dp * dp) * (1. - p.PDX3 * g * g) * p.LMUX * F;
  const T kx = k + (p.PHX1 + p.PHX2 * d) * p.LHX;
  const T Ex = vmin(T((p.PEX1 + p.PEX2 * d + p.PEX3 * d * d) * (1. - p.PEX4 * sgn(kx, kk, 1e-3)) * p.LEX), T(1.0), kk);
  const T fx0 = Dx * mf(Kx / safe(Cx * Dx), T(Cx), Ex, kx) + F * (p.PVX1 + p.PVX2 * d) * p.LVX * p.LMUX;
  const T Gx = weight((p.RBX1 + p.RBX3 * gs * gs) * cos(atan(p.RBX2 * k)) * p.LXAL, T(p.RCX1),
                      vmin(T(p.REX1 + p.REX2 * d), T(1.0), kk), a, T(p.RHX1));
  out.Fx = Gx * fx0;
  struct Lat
  {
    T force, K, sh, sv, B, C, mu;
  };
  auto lat = [&](const T & gg) {
    const T K = p.PKY1 * F0 * (1. + p.PPY1 * dp) * (1. - p.PKY3 * vabs(gg, kk, 1e-3)) *
                sin(p.PKY4 * atan(F / ((p.PKY2 + p.PKY5 * gg * gg) * F0 * (1. + p.PPY2 * dp)))) * p.LKY;
    const T Kcam = F * (p.PKY6 + p.PKY7 * d) * (1. + p.PPY5 * dp) * p.LKYC;
    const T svg = F * (p.PVY3 + p.PVY4 * d) * gg * p.LKYC * p.LMUY;
    const T sv = F * (p.PVY1 + p.PVY2 * d) * p.LVY * p.LMUY + svg;
    const T sh = (p.PHY1 + p.PHY2 * d) * p.LHY + (Kcam * gg - svg) / safe(K), ay = a + sh;
    const double C = p.PCY1 * p.LCY;
    const T mu = (p.PDY1 + p.PDY2 * d) * (1. + p.PPY3 * dp + p.PPY4 * dp * dp) * (1. - p.PDY3 * gg * gg) * p.LMUY;
    const T D = mu * F, B = K / safe(C * D);
    const T E = vmin(T((p.PEY1 + p.PEY2 * d) *
                       (1. + p.PEY5 * gg * gg - (p.PEY3 + p.PEY4 * gg) * sgn(ay, kk, 1e-3)) * p.LEY),
                     T(1.0), kk);
    return Lat{D * mf(B, T(C), E, ay) + sv, K, sh, sv, B, T(C), mu};
  };
  const Lat y = lat(gs), y0 = lat(T(0.0));
  const T Gy = weight((p.RBY1 + p.RBY4 * gs * gs) * cos(atan(p.RBY2 * (a - p.RBY3))) * p.LYKA, T(p.RCY1),
                      vmin(T(p.REY1 + p.REY2 * d), T(1.0), kk), k, T(p.RHY1 + p.RHY2 * d));
  const T svyk = y.mu * F * (p.RVY1 + p.RVY2 * d + p.RVY3 * gs) * cos(atan(p.RVY4 * a)) *
                 sin(p.RVY5 * atan(p.RVY6 * k)) * p.LVYKA;
  out.Fy = Gy * y.force + svyk;
  const T fy = out.Fy, fx = out.Fx;
  const double R = p.UNLOADED_RADIUS;
  const T Fm = value(F) < p.FZMIN ? T(F * (F / p.FZMIN) * (F / p.FZMIN)) : F;
  const T absg = vabs(g, kk, 1e-3);
  out.Mx = R * Fm * p.LMX *
             (p.QSX1 * p.LVMX - p.QSX2 * g * (1. + p.PPMX1 * dp) + p.QSX3 * fy / p.FNOMIN +
              p.QSX4 * cos(p.QSX5 * atan(pow(T(p.QSX6 * Fm / p.FNOMIN), 2.0))) *
                sin(p.QSX7 * g + p.QSX8 * atan(p.QSX9 * fy / p.FNOMIN)) +
              p.QSX10 * atan(p.QSX11 * Fm / p.FNOMIN) * g) +
           R * p.LMX * (fy * (p.QSX13 + p.QSX14 * absg) - Fm * p.QSX12 * g * absg);
  const T ar = a + y.sh + y.sv / safe(y.K);
  const T at = a + p.QHZ1 + p.QHZ2 * d + (p.QHZ3 + p.QHZ4 * d) * gs;
  const T Bt = (p.QBZ1 + p.QBZ2 * d + p.QBZ3 * d * d) * (1. + p.QBZ4 * g + p.QBZ5 * absg) * p.LKY /
               (p.LMUY + 1e-6 * (p.LMUY >= 0.0 ? 1.0 : -1.0));
  const double Ct = p.QCZ1;
  const T Dt = (p.QDZ1 + p.QDZ2 * d) * (1. - p.PPZ1 * dp) * (1. + p.QDZ3 * g + p.QDZ4 * g * g) * F * (R / F0) * p.LTR;
  const T Et = vmin(T((p.QEZ1 + p.QEZ2 * d + p.QEZ3 * d * d) *
                      (1. + (p.QEZ4 + p.QEZ5 * gs) * 2. / M_PI * atan(Bt * Ct * at))),
                    T(1.0), kk);
  const T Br = p.QBZ9 * p.LKY / (p.LMUY + 1e-6 * (p.LMUY >= 0.0 ? 1.0 : -1.0)) + p.QBZ10 * y.B * y.C;
  const T Dr = F * R *
               ((p.QDZ6 + p.QDZ7 * d) * p.LRES +
                ((p.QDZ8 + p.QDZ9 * d) * (1. + p.PPZ2 * dp) + (p.QDZ10 + p.QDZ11 * d) * vabs(gs, kk, 1e-3)) * gs *
                  p.LKZC) *
               p.LMUY * cos(a);
  const T ratio = pow(T(Kx / safe(y.K) * k), 2.0);
  // atan(sqrt(tan^2 + ratio)) with the sign of the angle: smooth near 0 in the smooth mode (derivative of the exact
  // form is undefined at alpha = kappa = 0)
  auto eq = [&](const T & ang) {
    const T t = tan(ang);
    const T r = kk.smooth ? sqrt(t * t + ratio + 1e-10) : sqrt(t * t + ratio);
    return vcopysign(atan(r), ang, kk, 1e-4);
  };
  const T areq = eq(ar), ateq = eq(at);
  const T trail = Dt * cos(Ct * atan(Bt * ateq - Et * (Bt * ateq - atan(Bt * ateq)))) * cos(alpha) * p.LFZO;
  const T arm = R * (p.SSZ1 + p.SSZ2 * fy / p.FNOMIN + (p.SSZ3 + p.SSZ4 * d) * g) * p.LS;
  out.Mz = -trail * Gy * y0.force + Dr * cos(atan(Br * areq)) + arm * fx;
  return out;
}
}  // namespace tam::ocd::flagship_ad
