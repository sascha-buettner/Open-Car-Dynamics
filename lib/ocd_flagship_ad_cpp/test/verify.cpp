// Copyright 2026 TUM Autonomous Motorsport
// Verification of the differentiable flagship model against the simulator:
//   flagship_ad_verify <params.txt> <snapshots.csv> <steps per row> [smooth eps]
// snapshots.csv: one simulator record per row (Flagship.step_snapshot keys as the header, plus x/gear_request,
// x/t_up, x/t_down), row k + 1 reached from row k by <steps> midpoint steps of the simulator's step with the inputs of
// row k + 1 held. The model integrates the same steps from every row and reports the state errors; at a few rows
// it compares the forward-mode derivatives (Dual1) of the right-hand side with central differences.

#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "ocd_flagship_ad_cpp/model.hpp"

using namespace tam::ocd::flagship_ad;

namespace
{
struct Table
{
  std::vector<std::string> keys;
  std::vector<std::vector<double>> rows;
  int col(const std::string & k) const
  {
    for (std::size_t i = 0; i < keys.size(); ++i)
      if (keys[i] == k) return static_cast<int>(i);
    throw std::invalid_argument("missing column " + k);
  }
};
Table read_csv(const std::string & path)
{
  std::ifstream in(path);
  if (!in) throw std::invalid_argument("cannot read " + path);
  Table t;
  std::string line, cell;
  std::getline(in, line);
  std::istringstream hs(line);
  while (std::getline(hs, cell, ',')) t.keys.push_back(cell);
  while (std::getline(in, line)) {
    std::istringstream ls(line);
    std::vector<double> row;
    while (std::getline(ls, cell, ',')) row.push_back(std::stod(cell));
    if (row.size() == t.keys.size()) t.rows.push_back(row);
  }
  return t;
}

template <class T>
Input<T> input_of(const Table & t, const std::vector<double> & row)
{
  Input<T> u;
  u.steer = row[t.col("input/steering_angle_rad")], u.throttle = row[t.col("input/throttle")];
  for (int i = 0; i < 4; ++i) u.p[i] = row[t.col("input/brake_pressure_Pa/" + std::to_string(i))];
  u.gear_desired = static_cast<int>(row[t.col("input/gear_desired")]);
  u.gear_request = static_cast<int>(row[t.col("x/gear_request")]);
  u.t_up = row[t.col("x/t_up")], u.t_down = row[t.col("x/t_down")];
  u.push_to_pass = row[t.col("input/push_to_pass")] > 0.5;
  return u;
}
}  // namespace

int main(int argc, char ** argv)
{
  if (argc < 4) {
    std::cerr << "usage: flagship_ad_verify <params.txt> <snapshots.csv> <steps per row> [smooth eps]\n";
    return 2;
  }
  const ParamMap pm = ParamMap::load(std::string(argv[1]));
  const Params p = Params::load(pm);
  const Table t = read_csv(argv[2]);
  const int steps = std::stoi(argv[3]);
  Kinks kinks;
  if (argc > 4) kinks.smooth = true, kinks.eps = std::stod(argv[4]);
  const Model<double> model(p, kinks);
  const auto names = state_names();
  std::array<int, sx::N> cols;
  for (int j = 0; j < sx::N; ++j) cols[j] = t.col(names[j]);
  const double h = pm.get("integration_step_size_s");

  std::array<double, sx::N> worst{}, scale{};
  std::array<int, sx::N> worst_row{};
  for (const auto & row : t.rows)
    for (int j = 0; j < sx::N; ++j) scale[j] = std::max(scale[j], std::abs(row[cols[j]]));
  double wall = 0.0;
  long evals = 0;
  std::printf("row      t      vx    gear  thr   p_FL bar  |dvx|      |dr|       |dkap|max  |dFz-proxy|\n");
  // VERIFY_FREE: one free-running integration over all rows (no reset to the simulator's states)
  const bool free_run = std::getenv("VERIFY_FREE") != nullptr;
  std::array<double, sx::N> x;
  for (int j = 0; j < sx::N; ++j) x[j] = t.rows[0][cols[j]];
  for (std::size_t k = 0; k + 1 < t.rows.size(); ++k) {
    if (!free_run)
      for (int j = 0; j < sx::N; ++j) x[j] = t.rows[k][cols[j]];
    const Input<double> u = input_of<double>(t, t.rows[k + 1]);
    std::array<double, 4> guess{0, 0, 0, 0};
    const auto t0 = std::chrono::steady_clock::now();
    // VERIFY_SUBSTEPS=N: the same midpoint scheme with h / N (the simulator's own integration error at N > 1)
    const int nsub = std::getenv("VERIFY_SUBSTEPS") ? std::atoi(std::getenv("VERIFY_SUBSTEPS")) : 1;
    const double hs = h / nsub;
    for (int s = 0; s < steps * nsub; ++s) {
      Eval<double> e1, e2;
      model.xdot(x.data(), u, e1, &guess);
      std::array<double, sx::N> xm;
      for (int j = 0; j < sx::N; ++j) xm[j] = x[j] + 0.5 * hs * e1.dx[j];
      model.xdot(xm.data(), u, e2, &guess);
      for (int j = 0; j < sx::N; ++j) x[j] += hs * e2.dx[j];
      evals += 2;
    }
    wall += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double dk = 0.0;
    for (int j = 0; j < sx::N; ++j) {
      const double err = std::abs(x[j] - t.rows[k + 1][cols[j]]);
      if (err > worst[j]) worst[j] = err, worst_row[j] = static_cast<int>(k + 1);
      if (j >= sx::kap && j < sx::kap + 4) dk = std::max(dk, err);
    }
    if (k % std::max<std::size_t>(1, t.rows.size() / 25) == 0)
      std::printf("%4zu %7.3f %7.2f %4d %5.2f %8.2f  %9.2e  %9.2e  %9.2e\n", k + 1,
                  t.rows[k + 1][t.col("native_time_s")], t.rows[k + 1][cols[sx::vx]], u.gear_desired, u.throttle,
                  u.p[0] / 1e5, std::abs(x[sx::vx] - t.rows[k + 1][cols[sx::vx]]),
                  std::abs(x[sx::r] - t.rows[k + 1][cols[sx::r]]), dk);
  }
  std::printf("\nworst error per state over %zu rows of %d steps (abs, rel. to max |state|, row):\n", t.rows.size() - 1,
              steps);
  for (int j = 0; j < sx::N; ++j)
    std::printf("  %-48s %10.3e %10.3e %5d\n", names[j].c_str(), worst[j], worst[j] / std::max(1e-12, scale[j]),
                worst_row[j]);
  std::printf("xdot (double, loads solved): %.1f us per evaluation\n", 1e6 * wall / std::max<long>(1, evals));

  // derivatives: Dual1 vs central differences at a few rows
  const bool verbose = std::getenv("VERIFY_VERBOSE") != nullptr;
  constexpr int ND = 8;
  const int dirs[ND] = {sx::vx, sx::vy, sx::r, sx::zw, sx::kap + 2, sx::alp, sx::w_ax, sx::steer_pos};
  const Model<Dual1<ND + 2>> md(p, kinks);
  double worst_rel = 0.0;
  for (std::size_t k : {t.rows.size() / 5, t.rows.size() / 2, 4 * t.rows.size() / 5}) {
    std::array<Dual1<ND + 2>, sx::N> xd;
    std::array<double, sx::N> xv;
    for (int j = 0; j < sx::N; ++j) xv[j] = t.rows[k][cols[j]], xd[j] = xv[j];
    for (int d = 0; d < ND; ++d) xd[dirs[d]] = Dual1<ND + 2>::variable(xv[dirs[d]], d);
    Input<Dual1<ND + 2>> ud;
    auto uv = input_of<double>(t, t.rows[k + 1]);
    uv.throttle += 0.00731, uv.p[0] += 5.3e3;  // off the table knots / the pressure clamp (one-sided there)
    ud.steer = uv.steer, ud.throttle = Dual1<ND + 2>::variable(uv.throttle, ND);
    for (int i = 0; i < 4; ++i) ud.p[i] = uv.p[i];
    ud.p[0] = Dual1<ND + 2>::variable(uv.p[0], ND + 1);
    ud.gear_desired = uv.gear_desired, ud.gear_request = uv.gear_request, ud.t_up = uv.t_up, ud.t_down = uv.t_down;
    Eval<Dual1<ND + 2>> ed;
    const auto t0 = std::chrono::steady_clock::now();
    md.xdot(xd.data(), ud, ed);
    const double us = 1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double row_worst = 0.0;
    for (int d = 0; d < ND + 2; ++d) {
      auto eval_at = [&](double eps) {
        auto x2 = xv;
        auto u2 = uv;
        if (d < ND) x2[dirs[d]] += eps;
        else if (d == ND) u2.throttle += eps;
        else u2.p[0] += eps;
        Eval<double> e;
        model.xdot(x2.data(), u2, e);
        return e.dx;
      };
      const double base = d < ND ? xv[dirs[d]] : (d == ND ? uv.throttle : uv.p[0]);
      const double eps = 1e-6 * std::max(1.0, std::abs(base)) * (d == ND + 1 ? 1e3 : 1.0);
      const auto a = eval_at(eps), b = eval_at(-eps);
      for (int j = 0; j < sx::N; ++j) {
        const double fd = (a[j] - b[j]) / (2 * eps), ad = ed.dx[j].g[d];
        const double rel = std::abs(fd - ad) / std::max(1e-6 * (1.0 + std::abs(ed.dx[j].v)), std::abs(fd) + 1e-12);
        if (std::abs(fd - ad) > 1e-6 * (1.0 + std::abs(fd))) {
          row_worst = std::max(row_worst, std::min(rel, 1.0));
          if (rel > 1e-4 && verbose) std::printf("    d%-2d %-44s fd %12.5e ad %12.5e\n", d, names[j].c_str(), fd, ad);
        }
      }
    }
    worst_rel = std::max(worst_rel, row_worst);
    std::printf("row %4zu: Dual1<%d> xdot %.0f us, worst relative derivative mismatch vs central FD %.2e\n", k,
                ND + 2, us, row_worst);
  }
  return 0;
}
