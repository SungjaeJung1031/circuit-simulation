#pragma once
// A charge-pump PLL, described by what its blocks do. It jumps from edge to edge: between two of them, everything is a known formula.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/pll
#include <algorithm>
#include <cmath>
#include <vector>

struct PllDesign {
  double reference = 10e6;  // frequency of the reference, in Hz
  double pump = 50e-6;      // current of the charge pump, in A
  double r = 10e3, c1 = 88e-12, c2 = 5e-12;  // the loop filter: r and c1 in a row, c2 beside them
  double base = 100e6;      // frequency of the oscillator at 0 V, in Hz
  double gain = 100e6;      // how much it rises for each volt, in Hz
  double supply = 1.2;      // the control voltage can't leave 0 ... supply
};

struct PllPoint {
  double time, control, frequency;  // at each edge
  double early;                     // by how much the divided edge came before that of the reference, in s
};

class Pll {
 public:
  Pll(const PllDesign& d, int divide, double control) : d_(d), divide_(divide), v_(control), v1_(control) {}
  void set_divider(int n) { divide_ = n; }

  // Runs until `stop` and adds a point at each edge of the reference.
  void run(double stop, std::vector<PllPoint>& out) {
    while (true) {
      const double to_reference = next_reference_ - t_;
      const double to_divided = time_until(divide_ - phase_, to_reference);
      const bool reference_first = to_reference <= to_divided;
      if (t_ + std::min(to_reference, to_divided) > stop) return advance(stop - t_);
      advance(reference_first ? to_reference : to_divided);
      if (reference_first) {
        next_reference_ = static_cast<double>(++edges_) / d_.reference;
        last_reference_ = t_;
        up_ = true;
        const double period = 1 / d_.reference;  // more than half a period too early is too late
        out.push_back({t_, v_, d_.base + d_.gain * v_, std::remainder(last_reference_ - last_divided_, period)});
      } else {
        phase_ = 0;
        last_divided_ = t_;
        down_ = true;
      }
      if (up_ && down_) up_ = down_ = false;  // both have come: the detector starts again
      v_ = std::clamp(v_, 0.0, d_.supply), v1_ = std::clamp(v1_, 0.0, d_.supply);
    }
  }
  double time() const { return t_; }
  double control() const { return v_; }

 private:
  // The filter for a constant current: the mean voltage rises in a straight line, and the difference between
  // both capacitors goes towards a fixed value.
  struct Filter {
    double mean, rise, gap, goal, tau, share;
    double voltage(double t) const { return mean + rise * t + share * (goal + (gap - goal) * std::exp(-t / tau)); }
    double integral(double t) const { return mean * t + rise * t * t / 2 + share * (goal * t + (gap - goal) * tau * (1 - std::exp(-t / tau))); }
  };
  Filter filter() const {
    const double i = up_ == down_ ? 0 : up_ ? d_.pump : -d_.pump, all = d_.c1 + d_.c2, tau = d_.r * d_.c1 * d_.c2 / all;
    return {(d_.c1 * v1_ + d_.c2 * v_) / all, i / all, v_ - v1_, i * tau / d_.c2, tau, d_.c1 / all};
  }
  double cycles(const Filter& f, double t) const { return d_.base * t + d_.gain * f.integral(t); }

  // The time until the oscillator has made `more` cycles, or something larger than `limit`
  double time_until(double more, double limit) const {
    const Filter f = filter();
    if (cycles(f, limit) < more) return limit * 2;
    double t = std::min(limit, more / (d_.base + d_.gain * v_)), low = 0, high = limit;
    for (int i = 0; i < 60; ++i) {  // Newton's method, kept between two bounds
      const double missing = cycles(f, t) - more;
      (missing > 0 ? high : low) = t;
      if (std::abs(missing) < 1e-12) break;
      t -= missing / (d_.base + d_.gain * f.voltage(t));
      if (!(t > low && t < high)) t = (low + high) / 2;
    }
    return t;
  }
  void advance(double h) {
    const Filter f = filter();
    phase_ += cycles(f, h);
    const double gap = f.goal + (f.gap - f.goal) * std::exp(-h / f.tau);
    v_ = f.voltage(h);
    v1_ = v_ - gap;
    t_ += h;
  }

  PllDesign d_;
  int divide_;
  double v_, v1_;            // the control voltage, and that of c1
  double t_ = 0, phase_ = 0;  // cycles of the oscillator since the last divided edge
  double next_reference_ = 0, last_reference_ = 0, last_divided_ = 0;
  long edges_ = 0;
  bool up_ = false, down_ = false;
};
