// A square grid of resistors: how much of the matrix is used, and how long does the elimination take?
#include <algorithm>
#include <chrono>
#include <cstdio>

#include "circuit/stamp.hpp"

Circuit grid(std::size_t side) {
  std::string file = "a grid of resistors\nv1 n0_0 0 1\n";
  const auto name = [](std::size_t r, std::size_t k) { return "n" + std::to_string(r) + "_" + std::to_string(k); };
  std::size_t number = 0;
  const auto add = [&](const std::string& a, const std::string& b) { file += "r" + std::to_string(++number) + " " + a + " " + b + " 1k\n"; };
  for (std::size_t r = 0; r < side; ++r)
    for (std::size_t k = 0; k < side; ++k) {
      if (k + 1 < side) add(name(r, k), name(r, k + 1));
      if (r + 1 < side) add(name(r, k), name(r + 1, k));
    }
  add(name(side - 1, side - 1), "0");
  return read_netlist(file);
}

int main() {
  for (const std::size_t side : {5u, 10u, 20u, 32u, 45u, 64u}) {
    const Circuit c = grid(side);
    Stamper stamper(c);
    const std::vector<double> nothing(stamper.size());
    const Equations e = stamper(nothing);
    std::size_t used = 0;
    for (std::size_t i = 1; i < e.system.n; ++i)
      for (std::size_t j = 1; j < e.system.n; ++j) used += e.system.at(i, j) != 0;
    const double n = double(e.system.n - 1);
    double best = 1e300, stamp = 1e300, corner = 0;
    for (int k = 0; k < (side < 40 ? 5 : 2); ++k) {
      const auto t0 = std::chrono::steady_clock::now();
      Equations again = stamper(nothing);
      const auto t1 = std::chrono::steady_clock::now();
      std::size_t failed = 0;
      const std::vector<double> x = solve(std::move(again.system), failed);
      const auto t2 = std::chrono::steady_clock::now();
      stamp = std::min(stamp, std::chrono::duration<double, std::milli>(t1 - t0).count());
      best = std::min(best, std::chrono::duration<double, std::milli>(t2 - t1).count());
      corner = x[c.nodes.size() - 1];
    }
    std::printf("%2zu x %2zu: %5.0f unknowns, %6zu of %9.0f places used (%.2f%%, %.1f per row), stamping %.3f ms, solving %9.3f ms, v = %.6f\n", side, side, n, used, n * n, 100 * double(used) / (n * n), double(used) / n, stamp, best, corner);
  }
}
