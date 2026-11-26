// Copyright 2026 TUM Autonomous Motorsport
// The templated MF6.2 forces against MF52::evaluate (FITTYP 62) and its exact derivatives against
// central finite differences. Coefficients: the public MF52 defaults, or 'NAME value' lines of a file given as
// the first argument (applied to both).
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <string>

#include "ocd_lap_models_cpp/mf62.hpp"
#include "ocd_tire_models_cpp/mf_52.hpp"

using tam::ocd::lap_models::Mf62Coefficients;

int main(int argc, char ** argv)
{
  // the public default tire of ocd_tire_models_cpp MF52 (main); its inflation and camber-stiffness terms are 0
  // there, arbitrary values here so that the test covers them
  std::map<std::string, double> coef = {
    {"FNOMIN", 3000.}, {"PCX1", 1.6}, {"PDX1", 1.5}, {"PDX2", -0.04}, {"PDX3", 0.1}, {"PEX1", 0.7},
    {"PEX2", -0.17}, {"PEX3", 0.023}, {"PEX4", -0.14}, {"PKX1", 30.7}, {"PKX2", 0.27}, {"PKX3", 0.13},
    {"RBX1", 17.4}, {"RBX2", 12.9}, {"RCX1", 1.1}, {"RHX1", 0.001}, {"PCY1", 1.5}, {"PDY1", 1.2},
    {"PDY2", -0.09}, {"PDY3", 0.1}, {"PEY1", 0.1}, {"PEY2", -1.2}, {"PEY3", 0.05}, {"PEY4", -8.1},
    {"PKY1", -75.5}, {"PKY2", 4.65}, {"PKY3", -0.6}, {"PKY4", 2.}, {"PHY1", 0.003}, {"PHY2", -0.0006},
    {"PVY1", 0.04}, {"PVY2", -0.02}, {"PVY3", -0.97}, {"PVY4", -0.41}, {"RBY1", 20.6}, {"RBY2", -23.5},
    {"RBY3", 0.001}, {"RCY1", 1.}, {"RHY1", -0.02}, {"RVY1", 0.16}, {"RVY2", 0.03}, {"RVY3", 27.5},
    {"RVY4", -29.7}, {"RVY5", 0.03}, {"PKY6", -0.5}, {"PKY7", -0.2}, {"PPX1", -0.4}, {"PPX2", 0.6},
    {"PPY1", -0.3}, {"PPY2", 0.8}, {"PPY3", -0.15}, {"PPY4", -0.25}};
  for (const char * l : {"LFZO", "LCX", "LMUX", "LEX", "LKX", "LHX", "LVX", "LXAL", "LCY", "LMUY", "LEY",
                         "LKY", "LKYC", "LHY", "LVY", "LYKA", "LVYKA"})
    coef[l] = 1.0;
  if (argc > 1) {
    coef.clear();
    std::ifstream in(argv[1]);
    std::string name;
    double v;
    while (in >> name >> v) coef[name] = v;
  }

  tam::ocd::tire_models::MF52 tire;
  tam::pmg::ParamReferenceManager parameters;
  tire.declare_parameters(&parameters, "");
  auto & pm = static_cast<tam::pmg::MgmtInterface &>(parameters);
  const double nompres = 2.0e5;
  pm.set_value("FITTYP", 62.);
  pm.set_value("UNLOADED_RADIUS", .35);
  pm.set_value("FZMIN", 100.);
  pm.set_value("NOMPRES", nompres);
  Mf62Coefficients c = Mf62Coefficients::from_map(coef, "");
  for (const auto & [name, field] : c.fields()) pm.set_value(name, *field);  // MF52 defaults differ

  std::mt19937 rng(3);
  std::uniform_real_distribution<double> uni(-1.0, 1.0);
  double max_err = 0.0, max_der = 0.0;
  for (int trial = 0; trial < 2000; ++trial) {
    const double Fz = 4000. + 3500. * uni(rng), alpha = 0.15 * uni(rng), kappa = 0.2 * uni(rng),
                 gamma = 0.07 * uni(rng), p_abs = nompres * (1. + 0.05 * uni(rng));
    const double dp = (p_abs - nompres) / nompres;
    const auto ref = tire.evaluate({kappa, alpha, Fz, gamma, p_abs});
    double fx, fy;
    tam::ocd::lap_models::mf62_forces(c, Fz, alpha, kappa, gamma, dp, fx, fy);
    max_err = std::max(
      max_err, std::max(std::abs(fx - ref.longitudinal_force_N), std::abs(fy - ref.lateral_force_N)));

    if (trial % 10 != 0) continue;
    // derivatives in (Fz, alpha, kappa, gamma) against central differences of the forces
    const auto l = tam::ocd::lap_models::mf62_local(c, Fz, alpha, kappa, gamma, dp);
    const double z0[4] = {Fz, alpha, kappa, gamma}, step[4] = {1e-1, 1e-6, 1e-6, 1e-6};
    auto f = [&](const double * z, double & ox, double & oy) {
      tam::ocd::lap_models::mf62_forces(c, z[0], z[1], z[2], z[3], dp, ox, oy);
    };
    for (int i = 0; i < 4; ++i) {
      double zp[4] = {z0[0], z0[1], z0[2], z0[3]}, zm[4] = {z0[0], z0[1], z0[2], z0[3]};
      zp[i] += step[i], zm[i] -= step[i];
      double xp, yp, xm, ym;
      f(zp, xp, yp);
      f(zm, xm, ym);
      const double scale = i == 0 ? 1.0 : 1e-3;  // N per N, N per mrad
      max_der = std::max(max_der, scale * std::abs((xp - xm) / (2 * step[i]) - l.gx[i]));
      max_der = std::max(max_der, scale * std::abs((yp - ym) / (2 * step[i]) - l.gy[i]));
      // Hessian row i from differences of the exact gradient
      const auto lp = tam::ocd::lap_models::mf62_local(c, zp[0], zp[1], zp[2], zp[3], dp);
      const auto lm = tam::ocd::lap_models::mf62_local(c, zm[0], zm[1], zm[2], zm[3], dp);
      for (int j = 0; j < 4; ++j) {
        const int k = i <= j ? tam::ocd::point_mass::packed_index(4, i, j)
                             : tam::ocd::point_mass::packed_index(4, j, i);
        const double sj = j == 0 ? 1.0 : 1e-3;
        max_der = std::max(max_der, scale * sj * std::abs((lp.gx[j] - lm.gx[j]) / (2 * step[i]) - l.hx[k]));
        max_der = std::max(max_der, scale * sj * std::abs((lp.gy[j] - lm.gy[j]) / (2 * step[i]) - l.hy[k]));
      }
    }
  }
  // the local pass chained into an outer Dual2 (chain_n) against the direct outer evaluation, with
  // the tire inputs nonlinear in the outer variables
  double max_chain = 0.0;
  for (int trial = 0; trial < 50; ++trial) {
    using D6 = tam::ocd::point_mass::Dual2<6>;
    D6 z[6];
    for (int i = 0; i < 6; ++i) z[i] = D6::variable(uni(rng), i);
    const D6 Fz = 4000. + 1500. * z[0] + 300. * z[1] * z[2], alpha = 0.08 * sin(z[1]) + 0.01 * z[3] * z[3],
             kappa = 0.05 * z[2] + 0.02 * z[4] * z[0], gamma = 0.05 + 0.01 * z[5] * z[1];
    D6 fx_c, fy_c, fx_d, fy_d;
    tam::ocd::lap_models::mf62_eval(c, Fz, alpha, kappa, gamma, 0.0, fx_c, fy_c);
    tam::ocd::lap_models::mf62_forces(c, Fz, alpha, kappa, gamma, 0.0, fx_d, fy_d);
    for (int k = 0; k < D6::nh; ++k)
      max_chain = std::max(max_chain, std::max(std::abs(fx_c.h[k] - fx_d.h[k]), std::abs(fy_c.h[k] - fy_d.h[k])));
    for (int k = 0; k < 6; ++k)
      max_chain = std::max(max_chain, std::max(std::abs(fx_c.g[k] - fx_d.g[k]), std::abs(fy_c.g[k] - fy_d.g[k])));
  }
  std::printf("max |force - MF52::evaluate| = %.3e N, max derivative error = %.3e (N, N/mrad scaled), "
              "chain_n vs direct %.3e\n", max_err, max_der, max_chain);
  return (max_err < 1e-6 && max_der < 1e-2 && max_chain < 1e-6) ? 0 : 1;
}
