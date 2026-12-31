#pragma once
// The wires that bring the supply to all gates of a chip: how much voltage is lost, and which wires carry too much.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/emir
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

struct Segment {
  std::size_t a, b;
  double width;        // um
  double current = 0;  // A, from a to b
};

struct PowerGrid {
  std::size_t n;             // n x n crossings
  double pitch, thickness;   // um
  std::vector<Segment> wires;
  std::vector<double> load;  // A, what the gates at each crossing take
  std::vector<char> pad;     // is the crossing connected to the package?
  std::vector<double> drop;  // V, how much is missing at each crossing
  int rounds = 0;

  PowerGrid(std::size_t crossings, double distance, double width, double thick)
      : n(crossings), pitch(distance), thickness(thick), load(n * n), pad(n * n), drop(n * n) {
    for (std::size_t y = 0; y < n; ++y)
      for (std::size_t x = 0; x < n; ++x) {
        if (x + 1 < n) wires.push_back({at(x, y), at(x + 1, y), width});
        if (y + 1 < n) wires.push_back({at(x, y), at(x, y + 1), width});
      }
  }

  std::size_t at(std::size_t x, std::size_t y) const { return y * n + x; }
  double conductance(const Segment& w) const { return w.width * thickness / (0.025 * pitch); }  // copper, 0.025 ohm um
  double density(const Segment& w) const { return std::abs(w.current) * 1e3 / (w.width * thickness); }  // mA per um^2

  // Kirchhoff's law at each crossing: what comes through the wires is what the gates take. Pads have no drop.
  // The conjugate gradient method: it never needs the matrix, only what the matrix does to a vector.
  void solve(double tolerance = 1e-10) {
    if (std::none_of(pad.begin(), pad.end(), [](char p) { return p; })) throw std::runtime_error("no pad: nobody delivers the current");
    std::vector<double> diagonal(n * n), r = load, z(n * n), p(n * n), q(n * n);
    for (const Segment& w : wires) diagonal[w.a] += conductance(w), diagonal[w.b] += conductance(w);
    const auto times_matrix = [&](const std::vector<double>& x, std::vector<double>& y) {
      std::fill(y.begin(), y.end(), 0.0);
      for (const Segment& w : wires) {
        const double current = conductance(w) * (x[w.a] - x[w.b]);
        y[w.a] += current, y[w.b] -= current;
      }
      for (std::size_t k = 0; k < y.size(); ++k)
        if (pad[k]) y[k] = 0;
    };
    const auto dot = [](const std::vector<double>& x, const std::vector<double>& y) {
      double sum = 0;
      for (std::size_t k = 0; k < x.size(); ++k) sum += x[k] * y[k];
      return sum;
    };
    std::fill(drop.begin(), drop.end(), 0.0);
    double largest = 0;
    for (std::size_t k = 0; k < r.size(); ++k) {
      if (pad[k]) r[k] = 0;
      z[k] = p[k] = r[k] / diagonal[k];
      largest = std::max(largest, std::abs(r[k]));
    }
    double rz = dot(r, z);
    for (rounds = 0; rz > 0 && rounds < 100000; ++rounds) {
      times_matrix(p, q);
      const double step = rz / dot(p, q);
      double left = 0;
      for (std::size_t k = 0; k < r.size(); ++k) {
        drop[k] += step * p[k], r[k] -= step * q[k];
        left = std::max(left, std::abs(r[k]));
      }
      if (left < tolerance * largest) break;
      for (std::size_t k = 0; k < r.size(); ++k) z[k] = r[k] / diagonal[k];
      const double now = dot(r, z);
      for (std::size_t k = 0; k < r.size(); ++k) p[k] = z[k] + now / rz * p[k];
      rz = now;
    }
    for (Segment& w : wires) w.current = conductance(w) * (drop[w.b] - drop[w.a]);  // toward the larger drop
  }

  double worst_drop() const { return *std::max_element(drop.begin(), drop.end()); }
  double worst_density() const {
    double most = 0;
    for (const Segment& w : wires) most = std::max(most, density(w));
    return most;
  }
  double metal() const {
    double sum = 0;
    for (const Segment& w : wires) sum += w.width * pitch;
    return sum;
  }
};

// Black's equation: how long a wire lives, compared with one at 1 times the current density and 105 degrees.
inline double lifetime(double density_factor, double celsius, double energy = 0.9, double power = 2) {
  constexpr double k = 8.617333e-5;  // eV per kelvin
  return std::pow(density_factor, -power) * std::exp(energy / k * (1 / (celsius + 273.15) - 1 / 378.15));
}
