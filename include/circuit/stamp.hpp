#pragma once
// From a list of elements to a matrix, and from there to the voltages (modified nodal analysis).
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/stamping
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "circuit/netlist.hpp"

// The equations a * x = b. Row 0 and column 0 belong to ground and are only there to be written to.
struct System {
  std::size_t n;
  std::vector<double> a, b;
  explicit System(std::size_t unknowns) : n(unknowns + 1), a(n * n), b(n) {}
  double& at(std::size_t row, std::size_t column) { return a[row * n + column]; }
  double at(std::size_t row, std::size_t column) const { return a[row * n + column]; }
};

// A conductance between the nodes p and q.
inline void stamp_conductance(System& s, std::size_t p, std::size_t q, double g) {
  s.at(p, p) += g;
  s.at(q, q) += g;
  s.at(p, q) -= g;
  s.at(q, p) -= g;
}

// A current that flows from p through the source to q.
inline void stamp_current(System& s, std::size_t p, std::size_t q, double current) {
  s.b[p] -= current;
  s.b[q] += current;
}

// A fixed voltage between p and q. Its current is a new unknown with the number k.
inline void stamp_voltage(System& s, std::size_t p, std::size_t q, std::size_t k, double volts) {
  s.at(p, k) += 1;  // the current leaves p ...
  s.at(q, k) -= 1;  // ... and enters q
  s.at(k, p) += 1;  // v(p) - v(q) = volts
  s.at(k, q) -= 1;
  s.b[k] += volts;
}

// Gaussian elimination. Returns x, or the number of a column without a usable pivot in `failed`.
inline std::vector<double> solve(System s, std::size_t& failed) {
  const std::size_t n = s.n;
  failed = 0;
  for (std::size_t k = 1; k < n; ++k) {
    std::size_t best = k;
    for (std::size_t i = k + 1; i < n; ++i)
      if (std::abs(s.at(i, k)) > std::abs(s.at(best, k))) best = i;
    if (std::abs(s.at(best, k)) < 1e-13) {
      failed = k;
      return {};
    }
    if (best != k) {
      for (std::size_t j = k; j < n; ++j) std::swap(s.at(k, j), s.at(best, j));
      std::swap(s.b[k], s.b[best]);
    }
    for (std::size_t i = k + 1; i < n; ++i) {
      const double factor = s.at(i, k) / s.at(k, k);
      if (factor == 0) continue;
      for (std::size_t j = k; j < n; ++j) s.at(i, j) -= factor * s.at(k, j);
      s.b[i] -= factor * s.b[k];
    }
  }
  std::vector<double> x(n);
  for (std::size_t k = n - 1; k > 0; --k) {
    double sum = s.b[k];
    for (std::size_t j = k + 1; j < n; ++j) sum -= s.at(k, j) * x[j];
    x[k] = sum / s.at(k, k);
  }
  return x;
}

inline double at_start(const Source& s) {  // the value of a source before anything moves
  return s.shape == "pwl" ? s.numbers[1] : s.numbers[0];
}

struct Equations {
  System system;
  std::vector<std::string> unknowns;  // "v(in)", ..., then "i(v1)", ...
};

// All elements at rest: no voltage changes, so a capacitor is a gap and an inductor a wire.
inline Equations operating_point_equations(const Circuit& c) {
  std::vector<std::string> unknowns;
  for (const std::string& name : c.nodes) unknowns.push_back("v(" + name + ")");
  for (const Element& e : c.elements)
    if (e.kind == 'v' || e.kind == 'l') unknowns.push_back("i(" + e.name + ")");

  System s(unknowns.size() - 1);
  std::size_t branch = c.nodes.size();
  for (const Element& e : c.elements) {
    switch (e.kind) {
      case 'r': stamp_conductance(s, e.nodes[0], e.nodes[1], 1 / e.value); break;
      case 'i': stamp_current(s, e.nodes[0], e.nodes[1], at_start(e.source)); break;
      case 'v': stamp_voltage(s, e.nodes[0], e.nodes[1], branch++, at_start(e.source)); break;
      case 'l': stamp_voltage(s, e.nodes[0], e.nodes[1], branch++, 0); break;
      case 'c': break;
      default: throw std::runtime_error("line " + std::to_string(e.line) + ": '" + e.name + "' isn't linear, and can't be stamped yet");
    }
  }
  return {std::move(s), std::move(unknowns)};
}

struct Solution {
  std::vector<std::string> names;
  std::vector<double> values;  // the first ones are the node voltages, beginning with 0 for ground
};

inline Solution operating_point(const Circuit& c) {
  Equations e = operating_point_equations(c);
  std::size_t failed = 0;
  std::vector<double> x = solve(std::move(e.system), failed);
  if (failed) throw std::runtime_error("no unique solution: nothing determines " + e.unknowns[failed]);
  return {std::move(e.unknowns), std::move(x)};
}
