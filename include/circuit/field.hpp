#pragma once
// The capacitance between wires, from the electric field in a cut through the chip.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/parasitics
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

inline constexpr double epsilon_oxide = 3.9 * 8.8541878e-3;  // of silicon dioxide, in fF per um

class Field {
 public:
  // `step` is the distance between two points of the grid, in um. The border is a mirror.
  Field(double width, double height, double step)
      : nx_(points(width, step)), ny_(points(height, step)), step_(step), owner_(nx_ * ny_, -1) {}

  // A piece of metal, from corner to corner. Returns its number.
  int conductor(double left, double bottom, double right, double top) {
    const int number = count_++;
    for (std::size_t j = index(bottom); j <= index(top) && j < ny_; ++j)
      for (std::size_t i = index(left); i <= index(right) && i < nx_; ++i) {
        int& o = owner_[j * nx_ + i];
        if (o >= 0) throw std::runtime_error("two conductors touch");
        o = number;
      }
    return number;
  }

  // Sets one conductor to 1 V and all others to 0 V. Returns the charge on each, in fF per um of length (times 1 V).
  std::vector<double> charges(int at_one_volt) {
    v_.assign(nx_ * ny_, 0);
    for (std::size_t k = 0; k < v_.size(); ++k)
      if (owner_[k] == at_one_volt) v_[k] = 1;
    // Everywhere else, the voltage is the mean of its four neighbours. Going 1.9 times as far gets there sooner.
    const double omega = 2 / (1 + std::sin(3.14159265358979 / static_cast<double>(std::max(nx_, ny_))));
    for (rounds = 1; rounds < 100000; ++rounds) {
      double most = 0;
      for (std::size_t j = 0; j < ny_; ++j)
        for (std::size_t i = 0; i < nx_; ++i) {
          const std::size_t k = j * nx_ + i;
          if (owner_[k] >= 0) continue;
          const double mean = (v_[i > 0 ? k - 1 : k + 1] + v_[i + 1 < nx_ ? k + 1 : k - 1] + v_[j > 0 ? k - nx_ : k + nx_] + v_[j + 1 < ny_ ? k + nx_ : k - nx_]) / 4;
          const double change = omega * (mean - v_[k]);
          v_[k] += change;
          most = std::max(most, std::abs(change));
        }
      if (most < 1e-9) break;
    }
    // The charge is the sum of the field that leaves the surface.
    std::vector<double> q(static_cast<std::size_t>(count_));
    const auto flow = [&](std::size_t a, std::size_t b, double share) {
      const double d = (v_[a] - v_[b]) * share * epsilon_oxide;
      if (owner_[a] >= 0) q[static_cast<std::size_t>(owner_[a])] += d;
      if (owner_[b] >= 0) q[static_cast<std::size_t>(owner_[b])] -= d;
    };
    for (std::size_t j = 0; j < ny_; ++j)
      for (std::size_t i = 0; i < nx_; ++i) {
        const std::size_t k = j * nx_ + i;
        if (i + 1 < nx_) flow(k, k + 1, j == 0 || j + 1 == ny_ ? 0.5 : 1);
        if (j + 1 < ny_) flow(k, k + nx_, i == 0 || i + 1 == nx_ ? 0.5 : 1);
      }
    return q;
  }

  int rounds = 0;

 private:
  static std::size_t points(double length, double step) { return static_cast<std::size_t>(std::lround(length / step)) + 1; }
  std::size_t index(double x) const { return static_cast<std::size_t>(std::lround(x / step_)); }

  std::size_t nx_, ny_;
  double step_;
  int count_ = 0;
  std::vector<int> owner_;  // for each point the conductor, or -1
  std::vector<double> v_;
};

struct WireShape {
  double width = 0.14, space = 0.14, thickness = 0.25, height = 0.25;  // um. `height`: the insulator below and above
};
struct WireCapacitance {
  double ground, neighbour;  // fF per um, `neighbour` for each side
  double total(int neighbours) const { return ground + neighbours * neighbour; }
};

// A wire between two planes: the layers below and above, which are full of other wires.
inline WireCapacitance wire_capacitance(const WireShape& w, int neighbours, double step = 0.01) {
  const double beside = 4 * w.height, pitch = w.width + w.space, middle = beside + pitch;
  Field f(2 * middle + w.width, 2 * w.height + w.thickness, step);
  const double all = 2 * middle + w.width, top = w.height + w.thickness;
  const int below = f.conductor(0, 0, all, 0), above = f.conductor(0, top + w.height, all, top + w.height);
  const int wire = f.conductor(middle, w.height, middle + w.width, top);
  const int right = neighbours > 0 ? f.conductor(middle + pitch, w.height, middle + pitch + w.width, top) : -1;
  if (neighbours > 1) f.conductor(middle - pitch, w.height, middle - pitch + w.width, top);
  const auto q = f.charges(wire);
  return {-q[static_cast<std::size_t>(below)] - q[static_cast<std::size_t>(above)], right < 0 ? 0 : -q[static_cast<std::size_t>(right)]};
}
