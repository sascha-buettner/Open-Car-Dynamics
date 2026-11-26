// Copyright 2026 TUM Autonomous Motorsport
// Exact rollout sensitivities of the flagship model vs finite differences:
//   flagship_ad_sensitivities <params.txt> <snapshots.csv> <row> <rows H> [brake MPa]
// From the simulator snapshot <row>: H input rows of 0.1 s (steering request, throttle, front / rear brake
// pressure, held over the simulator's midpoint steps). Forward mode (Dual1<4 H>) gives the Jacobian of
// the end state (speed, lateral position, heading, travelled distance) w.r.t. all 4 H inputs in one rollout;
// central differences with the window optimiser's steps (steer 1e-4 rad, throttle 2e-3, pressure 0.02 MPa) need
// 2 x 4 H rollouts. Reports the relative difference per input class and the costs.

#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "ocd_flagship_ad_cpp/model.hpp"

using namespace tam::ocd::flagship_ad;

namespace
{
double step_s = 0.0;  // the simulator's integration step [s] (parameter dump)

std::vector<std::string> header;
std::vector<double> read_row(const std::string & path, int row)
{
  std::ifstream in(path);
  std::string line, cell;
  std::getline(in, line);
  std::istringstream hs(line);
  while (std::getline(hs, cell, ',')) header.push_back(cell);
  for (int r = 0; r <= row; ++r) std::getline(in, line);
  std::vector<double> v;
  std::istringstream ls(line);
  while (std::getline(ls, cell, ',')) v.push_back(std::stod(cell));
  return v;
}
int col(const std::string & k)
{
  for (std::size_t i = 0; i < header.size(); ++i)
    if (header[i] == k) return static_cast<int>(i);
  throw std::invalid_argument("missing " + k);
}

template <int H>
struct Rollout
{
  static constexpr int N = 4 * H;
  // end outputs: vx, y, psi, x (distance along the start heading)
  template <class T>
  static std::array<T, 4> run(const Model<T> & m, const std::array<double, sx::N> & x0, const std::array<T, N> & u,
                              int gear)
  {
    std::array<T, sx::N> x;
    for (int j = 0; j < sx::N; ++j) x[j] = T(x0[j]);
    std::array<double, 4> guess{0, 0, 0, 0};
    const double h = step_s;
    for (int k = 0; k < H; ++k) {
      Input<T> in;
      in.steer = u[4 * k], in.throttle = u[4 * k + 1];
      in.p[0] = in.p[1] = u[4 * k + 2] * 1e6, in.p[2] = in.p[3] = u[4 * k + 3] * 1e6;
      in.gear_desired = in.gear_request = gear;
      for (int st = 0, n = static_cast<int>(std::lround(0.1 / h)); st < n; ++st) {
        Eval<T> e1, e2;
        m.xdot(x.data(), in, e1, &guess);
        std::array<T, sx::N> xm;
        for (int j = 0; j < sx::N; ++j) xm[j] = x[j] + (0.5 * h) * e1.dx[j];
        m.xdot(xm.data(), in, e2, &guess);
        for (int j = 0; j < sx::N; ++j) x[j] = x[j] + h * e2.dx[j];
      }
    }
    return {x[sx::vx], x[sx::y], x[sx::psi], x[sx::x]};
  }
};

template <int H>
int study(const Params & p, const std::array<double, sx::N> & x0, int gear, double brake)
{
  constexpr int N = 4 * H;
  const Model<double> md(p, Kinks{});
  const Model<Dual1<N>> ma(p, Kinks{});
  std::array<double, N> u;
  for (int k = 0; k < H; ++k) {
    const bool braking = brake > 0.0 && k >= H / 3 && k < 2 * H / 3;
    u[4 * k] = 0.01 + 0.004 * k / H;                 // steering request
    u[4 * k + 1] = braking ? 0.0 : 0.8123;            // throttle
    u[4 * k + 2] = braking ? brake : 0.0;           // front pressure [MPa]
    u[4 * k + 3] = braking ? 0.6 * brake : 0.0;     // rear pressure [MPa]
  }
  std::array<Dual1<N>, N> ud;
  for (int i = 0; i < N; ++i) ud[i] = Dual1<N>::variable(u[i], i);
  auto t0 = std::chrono::steady_clock::now();
  const auto ya = Rollout<H>::template run<Dual1<N>>(ma, x0, ud, gear);
  const double t_ad = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  const double eps[4] = {1e-4, 2e-3, 0.02, 0.02};
  double worst[4] = {0, 0, 0, 0}, mean[4] = {0, 0, 0, 0};
  int cnt[4] = {0, 0, 0, 0};
  t0 = std::chrono::steady_clock::now();
  for (int i = 0; i < N; ++i) {
    auto up = u, um = u;
    up[i] += eps[i % 4], um[i] -= eps[i % 4];
    if (um[i] < 0.0 && i % 4 >= 2) um[i] = u[i];  // pressures stay >= 0 (one-sided there)
    const double den = up[i] - um[i];
    const auto yp = Rollout<H>::template run<double>(md, x0, up, gear);
    const auto ym = Rollout<H>::template run<double>(md, x0, um, gear);
    for (int o = 0; o < 4; ++o) {
      const double fd = (yp[o] - ym[o]) / den, ad = ya[o].g[i];
      const double scale = std::max(1e-9, std::abs(ad));
      if (std::abs(ad) < 1e-8 && std::abs(fd) < 1e-8) continue;
      const double rel = std::abs(fd - ad) / std::max(scale, 1e-3 * std::abs(ya[o].v) / H);
      worst[i % 4] = std::max(worst[i % 4], rel), mean[i % 4] += rel, ++cnt[i % 4];
    }
  }
  const double t_fd = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  const char * names[4] = {"steering", "throttle", "p_front", "p_rear"};
  std::printf("horizon %.1f s (%d rows, %d inputs), brake %.1f MPa: end vx %.3f m/s, y %.3f m\n", 0.1 * H, H, N,
              brake, ya[0].v, ya[1].v);
  for (int c = 0; c < 4; ++c)
    std::printf("  %-9s FD vs AD: mean rel %.2e, worst %.2e\n", names[c], cnt[c] ? mean[c] / cnt[c] : 0.0, worst[c]);
  std::printf("  cost: AD (Dual1<%d>, one rollout) %.1f s; central FD (%d rollouts) %.1f s; one double rollout %.2f s\n",
              N, t_ad, 2 * N, t_fd, t_fd / (2 * N));
  return 0;
}
}  // namespace

int main(int argc, char ** argv)
{
  if (argc < 5) {
    std::fprintf(stderr, "usage: flagship_ad_sensitivities <params.txt> <snapshots.csv> <row> <H 10|25|50> [brake MPa]\n");
    return 2;
  }
  const ParamMap pm = ParamMap::load(std::string(argv[1]));
  const Params p = Params::load(pm);
  step_s = pm.get("integration_step_size_s");
  const auto row = read_row(argv[2], std::stoi(argv[3]));
  const auto names = state_names();
  std::array<double, sx::N> x0;
  for (int j = 0; j < sx::N; ++j) x0[j] = row[col(names[j])];
  const int gear = static_cast<int>(row[col("input/gear_desired")]);
  const int H = std::stoi(argv[4]);
  const double brake = argc > 5 ? std::stod(argv[5]) : 0.0;
  if (H == 10) return study<10>(p, x0, gear, brake);
  if (H == 25) return study<25>(p, x0, gear, brake);
  if (H == 50) return study<50>(p, x0, gear, brake);
  std::fprintf(stderr, "H must be 10, 25 or 50\n");
  return 2;
}
