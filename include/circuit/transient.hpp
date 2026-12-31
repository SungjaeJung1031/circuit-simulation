#pragma once
// How the voltages of a circuit move in time: many small steps, each solved like the state at rest.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/transient-simulation
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "circuit/netlist.hpp"
#include "circuit/stamp.hpp"

enum class Method { backward_euler, trapezoidal, gear2 };

struct TransientOptions {
  double stop = 0;
  double max_step = 0;       // 0: a fiftieth of the whole time
  double tolerance = 1e-4;   // the error that one step may make, in volts
  double fixed_step = 0;     // above 0: always this step, whatever the error is
  Method method = Method::trapezoidal;
};

struct Transient {
  std::vector<std::string> names;
  std::vector<double> times;
  std::vector<std::vector<double>> values;  // for each time: 0 for ground, the node voltages, the currents
  long rounds = 0;                          // of Newton's method, all together
  long too_inaccurate = 0, not_settled = 0;  // steps that were repeated with a smaller length
  double stamping = 0, solving = 0;         // seconds
};

// The slope of a voltage at the new time, as slope = a * v(new) + rest. `rest` only contains what is known already.
struct Slope {
  double a, rest;
};
struct History {
  double now = 0, before = 0;  // the value at the last two times
  double slope = 0;            // its slope at the last time
};
inline Slope slope_formula(Method method, double h, double h_before, const History& x) {
  switch (method) {
    case Method::trapezoidal: return {2 / h, -2 / h * x.now - x.slope};
    case Method::gear2: {
      const double r = h / h_before;
      return {(1 + 2 * r) / (h * (1 + r)), -(1 + r) / h * x.now + r * r / (h * (1 + r)) * x.before};
    }
    default: return {1 / h, -1 / h * x.now};
  }
}

class TransientSolver {
 public:
  TransientSolver(const Circuit& c, const TransientOptions& options) : c_(c), o_(options), stamp_(c) {
    if (o_.stop <= 0) throw std::runtime_error("the end of the simulation has to be above 0");
    if (o_.max_step <= 0) o_.max_step = o_.stop / 50;
    if (o_.fixed_step > 0) o_.max_step = o_.fixed_step;
    find_corners();
  }

  Transient run() {
    begin();
    while (time() < o_.stop * (1 - 1e-12)) step(o_.stop);
    return std::move(out_);
  }

  // The same in single steps, for a simulator that has something else to do between them.
  void begin() {
    Solution start = operating_point(c_);
    out_ = {};
    out_.names = start.names;
    out_.times.push_back(0);
    out_.values.push_back(start.values);
    remember_start(start.values);
    s_.t = s_.h_before = 0;
    s_.h = first_step(0);
    s_.since = 1;
  }
  double time() const { return s_.t; }
  const std::vector<double>& now() const { return out_.values.back(); }
  Transient& result() { return out_; }

  // One step, as long as the accuracy allows, but not beyond `limit` or the next corner
  void step(double limit) {
    while (true) {
      const auto next_corner = std::upper_bound(corners_.begin(), corners_.end(), s_.t * (1 + 1e-12));
      const bool corner_first = next_corner != corners_.end() && *next_corner <= limit * (1 + 1e-12);
      const double end = corner_first ? *next_corner : limit;
      double h = std::min(s_.h, o_.max_step);
      const bool at_end = s_.t + h >= end * (1 - 1e-12);
      const double wanted = h;
      if (at_end) h = end - s_.t;
      const Method method = s_.since < 2 ? Method::backward_euler : o_.method;  // at first, there is nothing to look back at

      std::vector<double> next = now();
      if (!settle(out_, next, at_end ? end : s_.t + h, h, s_.h_before, method)) {
        ++out_.not_settled;
        s_.h = h / 8;
        if (s_.h < o_.stop * 1e-13) throw std::runtime_error("at " + std::to_string(s_.t) + " s, the voltages don't settle");
        continue;
      }
      double grow = 2;
      if (o_.fixed_step <= 0) {
        const double error = step_error(out_, next, s_.t + h, h, s_.h_before, s_.since, method);
        grow = 0.9 * std::pow(o_.tolerance / std::max(error, 1e-300), method == Method::backward_euler || s_.since < 3 ? 1.0 / 2 : 1.0 / 3);
        if (error > o_.tolerance && h > o_.stop * 1e-12) {
          ++out_.too_inaccurate;
          s_.h = h * std::clamp(grow, 0.1, 0.9);
          continue;
        }
      }
      remember(next, h, s_.h_before, method);
      s_.t = at_end ? end : s_.t + h;
      out_.times.push_back(s_.t);
      out_.values.push_back(std::move(next));
      s_.h_before = h;
      ++s_.since;
      s_.h = o_.fixed_step > 0 ? o_.fixed_step : std::max(h * std::min(grow, 2.0), at_end && !corner_first ? std::min(wanted, h * grow) : 0.0);
      if (at_end && (corner_first || limit >= o_.stop) && o_.fixed_step <= 0) corner_now();
      return;
    }
  }
  // Something changes suddenly at this moment: the slopes jump, so the past is no guide any more.
  void corner_now() {
    s_.since = 1;
    s_.h = std::min(first_step(s_.t), s_.h_before > 0 ? s_.h_before / 10 : 1e300);  // the first step can't be checked, so it has to be short
  }
  void add_corner(double t) { corners_.insert(std::upper_bound(corners_.begin(), corners_.end(), t), t); }

  // To go back in time
  struct State {
    double t = 0, h = 0, h_before = 0;
    std::size_t since = 1;  // points after the last corner, this one included
    std::vector<History> history;
    std::vector<std::array<History, 4>> charges;
    std::size_t points = 0;
  };
  State save() const {
    State copy = s_;
    copy.history = history_, copy.charges = charges_, copy.points = out_.times.size();
    return copy;
  }
  void restore(const State& state) {
    s_ = state;
    history_ = state.history, charges_ = state.charges;
    out_.times.resize(state.points), out_.values.resize(state.points);
  }

 private:
  // The times at which a source changes its direction suddenly.
  void find_corners() {
    edge_ = o_.stop / 1000;
    for (const Element& e : c_.elements) {
      const std::vector<double>& n = e.source.numbers;
      if (e.source.shape == "pwl")
        for (std::size_t i = 0; i < n.size(); i += 2) corners_.push_back(n[i]);
      if (e.source.shape == "sin" && n.size() > 3) corners_.push_back(n[3]);
      if (e.source.shape != "pulse") continue;
      const auto get = [&](std::size_t i) { return i < n.size() ? n[i] : 0; };
      const double rise = get(3) > 0 ? n[3] : edge_, fall = get(4) > 0 ? n[4] : edge_, period = get(6);
      for (double t = get(2); t < o_.stop; t += period) {
        for (const double d : {0.0, rise, rise + get(5), rise + get(5) + fall}) corners_.push_back(t + d);
        if (period <= 0) break;
      }
    }
    std::erase_if(corners_, [&](double t) { return t <= 0 || t >= o_.stop; });
    std::sort(corners_.begin(), corners_.end());
    std::vector<double> apart;
    for (const double t : corners_)
      if (apart.empty() || t - apart.back() > o_.stop * 1e-11) apart.push_back(t);
    corners_ = std::move(apart);
  }
  double first_step(double t) const {
    if (o_.fixed_step > 0) return o_.fixed_step;
    const auto next = std::upper_bound(corners_.begin(), corners_.end(), t * (1 + 1e-12));
    return std::min(o_.max_step, (next == corners_.end() ? o_.stop : *next) - t) / 100;
  }

  double across(const Element& e, const std::vector<double>& x) const { return x[e.nodes[0]] - x[e.nodes[1]]; }
  void remember_start(const std::vector<double>& x) {
    history_.assign(c_.elements.size(), {});
    charges_.assign(c_.elements.size(), {});
    std::size_t branch = c_.nodes.size();
    for (std::size_t i = 0; i < c_.elements.size(); ++i) {
      const Element& e = c_.elements[i];
      if (e.kind == 'c') history_[i] = {across(e, x), across(e, x), 0};
      if (e.kind == 'l') history_[i] = {x[branch], x[branch], 0};
      if (stamp_.has_charges(e)) {
        const auto q = stamp_.charges(e, x).charge;
        for (std::size_t k = 0; k < 4; ++k) charges_[i][k] = {q[k], q[k], 0};
      }
      if (e.kind == 'v' || e.kind == 'l') ++branch;
    }
  }
  void remember(const std::vector<double>& x, double h, double h_before, Method method) {
    std::size_t branch = c_.nodes.size();
    for (std::size_t i = 0; i < c_.elements.size(); ++i) {
      const Element& e = c_.elements[i];
      if (e.kind == 'c' || e.kind == 'l') {
        const double value = e.kind == 'c' ? across(e, x) : x[branch];
        const Slope s = slope_formula(method, h, h_before, history_[i]);
        history_[i] = {value, history_[i].now, s.a * value + s.rest};
      }
      if (stamp_.has_charges(e)) {
        const auto q = stamp_.charges(e, x).charge;
        for (std::size_t k = 0; k < 4; ++k) {
          const Slope s = slope_formula(method, h, h_before, charges_[i][k]);
          charges_[i][k] = {q[k], charges_[i][k].now, s.a * q[k] + s.rest};
        }
      }
      if (e.kind == 'v' || e.kind == 'l') ++branch;
    }
  }

  // One time step: Newton's method, as for the state at rest, but with capacitors and inductors.
  bool settle(Transient& out, std::vector<double>& x, double t, double h, double h_before, Method method) {
    using Clock = std::chrono::steady_clock;
    stamp_.set_time(t, edge_);
    for (int round = 0; round < 40; ++round) {
      const auto t0 = Clock::now();
      Equations e = stamp_(x);
      std::size_t branch = c_.nodes.size();
      for (std::size_t i = 0; i < c_.elements.size(); ++i) {
        const Element& part = c_.elements[i];
        if (part.kind == 'c') {  // i = C * slope of v
          const Slope s = slope_formula(method, h, h_before, history_[i]);
          stamp_conductance(e.system, part.nodes[0], part.nodes[1], part.value * s.a);
          stamp_current(e.system, part.nodes[0], part.nodes[1], part.value * s.rest);
        } else if (part.kind == 'l') {  // v = L * slope of i
          const Slope s = slope_formula(method, h, h_before, history_[i]);
          e.system.at(branch, branch) -= part.value * s.a;
          e.system.b[branch] += part.value * s.rest;
        } else if (stamp_.has_charges(part)) {  // the current into each end is the slope of its charge
          const Stamper::Charges q = stamp_.charges(part, x);
          for (std::size_t k = 0; k < 4; ++k) {
            const Slope s = slope_formula(method, h, h_before, charges_[i][k]);
            double known = s.a * q.charge[k] + s.rest;
            for (std::size_t j = 0; j < 4; ++j) {
              e.system.at(part.nodes[k], part.nodes[j]) += s.a * q.slope[k][j];
              known -= s.a * q.slope[k][j] * x[part.nodes[j]];
            }
            e.system.b[part.nodes[k]] -= known;
          }
        }
        if (part.kind == 'v' || part.kind == 'l') ++branch;
      }
      const auto t1 = Clock::now();
      std::size_t failed = 0;
      std::vector<double> next = solve(std::move(e.system), failed);
      const auto t2 = Clock::now();
      out.stamping += std::chrono::duration<double>(t1 - t0).count();
      out.solving += std::chrono::duration<double>(t2 - t1).count();
      ++out.rounds;
      if (failed) return false;
      bool same = !stamp_.limited();
      for (std::size_t k = 1; k < x.size(); ++k) same = same && std::abs(next[k] - x[k]) <= 1e-7 + 1e-6 * std::abs(next[k]);
      x = std::move(next);
      if (same || !stamp_.curved()) return true;
    }
    return false;
  }

  // How far off is this step? Bends in the curve through the last points tell it.
  double step_error(const Transient& out, const std::vector<double>& next, double t, double h, double h_before, std::size_t since, Method method) const {
    const std::size_t last = out.times.size() - 1;
    if (since < 2) return 0;  // two points are always a straight line
    const double t1 = out.times[last], t2 = out.times[last - 1];
    double worst = 0;
    for (std::size_t k = 1; k < c_.nodes.size(); ++k) {
      const double x1 = out.values[last][k], x2 = out.values[last - 1][k];
      const double d1 = (next[k] - x1) / (t - t1), d2 = (x1 - x2) / (t1 - t2), bend = (d1 - d2) / (t - t2);  // half of the second derivative
      double error = h * h * std::abs(bend);
      if (method != Method::backward_euler && since >= 3) {
        const double t3 = out.times[last - 2], x3 = out.values[last - 2][k];
        const double bend_before = (d2 - (x2 - x3) / (t2 - t3)) / (t1 - t3);
        const double third = std::abs((bend - bend_before) / (t - t3));  // a sixth of the third derivative
        error = method == Method::trapezoidal ? h * h * h / 2 * third : h * h * (h + h_before) * (h + h_before) / (2 * h + h_before) * third;
      }
      worst = std::max(worst, error);
    }
    return worst;
  }

  const Circuit& c_;
  TransientOptions o_;
  State s_;
  Transient out_;
  Stamper stamp_;
  std::vector<double> corners_;
  std::vector<History> history_;
  std::vector<std::array<History, 4>> charges_;  // of the transistors, at each end
  double edge_ = 0;
};

inline Transient transient(const Circuit& c, const TransientOptions& options) { return TransientSolver(c, options).run(); }
