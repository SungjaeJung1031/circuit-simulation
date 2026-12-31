#pragma once
// AC analysis: how a circuit answers to small waves of every frequency.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/emir
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "circuit/stamp.hpp"

using Complex = std::complex<double>;

// Gaussian elimination, the same as for real numbers. Row and column 0 belong to ground and are left out.
inline std::vector<Complex> solve_complex(std::vector<Complex> a, std::vector<Complex> b) {
  const std::size_t n = b.size();
  for (std::size_t k = 1; k < n; ++k) {
    std::size_t best = k;
    for (std::size_t i = k + 1; i < n; ++i)
      if (std::abs(a[i * n + k]) > std::abs(a[best * n + k])) best = i;
    if (std::abs(a[best * n + k]) < 1e-18) throw std::runtime_error("no unique solution");
    if (best != k) {
      for (std::size_t j = k; j < n; ++j) std::swap(a[k * n + j], a[best * n + j]);
      std::swap(b[k], b[best]);
    }
    for (std::size_t i = k + 1; i < n; ++i) {
      const Complex factor = a[i * n + k] / a[k * n + k];
      if (factor == 0.0) continue;
      for (std::size_t j = k; j < n; ++j) a[i * n + j] -= factor * a[k * n + j];
      b[i] -= factor * b[k];
    }
  }
  for (std::size_t k = n - 1; k > 0; --k) {
    for (std::size_t j = k + 1; j < n; ++j) b[k] -= a[k * n + j] * b[j];
    b[k] /= a[k * n + k];
  }
  b[0] = 0;
  return b;
}

class AcAnalysis {
 public:
  // Finds the state at rest first. For small waves around it, all curves are straight lines.
  explicit AcAnalysis(const Circuit& c) : c_(c), rest_(operating_point(c)), size_(rest_.values.size()), g_(size_ * size_), c_matrix_(size_ * size_) {
    for (std::size_t i = 0; i < g_.size(); ++i) g_[i] = rest_.last.system.a[i];
    Stamper stamp(c);
    std::size_t branch = c.nodes.size();
    const auto add = [&](std::size_t p, std::size_t q, double value) { c_matrix_[p * size_ + q] += value; };
    for (const Element& e : c.elements) {
      const auto& n = e.nodes;
      if (e.kind == 'c') add(n[0], n[0], e.value), add(n[1], n[1], e.value), add(n[0], n[1], -e.value), add(n[1], n[0], -e.value);
      if (e.kind == 'l') add(branch, branch, -e.value);  // v = j omega L i
      if (e.kind == 'm' && stamp.has_charges(e)) {
        const Stamper::Charges q = stamp.charges(e, rest_.values);
        for (std::size_t k = 0; k < 4; ++k)
          for (std::size_t j = 0; j < 4; ++j) add(n[k], n[j], q.slope[k][j]);
      }
      if (e.kind == 'v' || e.kind == 'l') ++branch;
    }
  }

  // All voltages and currents, if one source makes a wave of size 1, and all others stay still.
  std::vector<Complex> at(double frequency, const std::string& source) const {
    const Complex jw(0, 2 * 3.14159265358979323846 * frequency);
    std::vector<Complex> a(size_ * size_), b(size_);
    for (std::size_t i = 0; i < a.size(); ++i) a[i] = g_[i] + jw * c_matrix_[i];
    std::size_t branch = c_.nodes.size();
    bool found = false;
    for (const Element& e : c_.elements) {
      if (e.name == source && e.kind == 'v') b[branch] = 1, found = true;
      if (e.name == source && e.kind == 'i') b[e.nodes[0]] -= 1, b[e.nodes[1]] += 1, found = true;
      if (e.kind == 'v' || e.kind == 'l') ++branch;
    }
    if (!found) throw std::runtime_error("no source " + source);
    return solve_complex(std::move(a), std::move(b));
  }

  std::size_t number(const std::string& node) const {
    const auto found = std::find(rest_.names.begin(), rest_.names.end(), "v(" + node + ")");
    if (found == rest_.names.end()) throw std::runtime_error("no node " + node);
    return static_cast<std::size_t>(found - rest_.names.begin());
  }

 private:
  const Circuit& c_;
  Solution rest_;
  std::size_t size_;
  std::vector<double> g_, c_matrix_;  // what answers at once, and what answers to changes
};
