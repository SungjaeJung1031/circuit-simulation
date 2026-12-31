#pragma once
// Two simulators in one: a digital one that jumps from event to event, and the analog one that goes in small steps.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/mixed-signal
#include <algorithm>
#include <cstddef>
#include <functional>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

#include "circuit/transient.hpp"

// The digital side: signals that are 0 or 1, and a list of changes in the order of time.
class Digital {
 public:
  using Signal = std::size_t;
  Signal signal(bool value = false) {
    values_.push_back(value);
    watchers_.emplace_back();
    return values_.size() - 1;
  }
  bool operator[](Signal s) const { return values_[s]; }
  double time() const { return time_; }
  double next() const { return events_.empty() ? 1e300 : events_.top().time; }
  long count() const { return count_; }

  // `what` is called each time the signal changes.
  void watch(Signal s, std::function<void()> what) { watchers_[s].push_back(std::move(what)); }
  // The signal gets this value after a delay.
  void set(Signal s, bool value, double delay) { set_at(s, value, time_ + delay); }
  void set_at(Signal s, bool value, double time) { events_.push({time, order_++, s, value}); }

  // Works off all events up to this time.
  void run_until(double end) {
    while (!events_.empty() && events_.top().time <= end) {
      const Event e = events_.top();
      events_.pop();
      time_ = e.time;
      if (values_[e.signal] == e.value) continue;
      values_[e.signal] = e.value;
      ++count_;
      for (const auto& what : watchers_[e.signal]) what();
    }
    time_ = end;
  }

 private:
  struct Event {
    double time;
    long order;  // of two events at the same time, the one that was planned first
    Signal signal;
    bool value;
    bool operator<(const Event& o) const { return time != o.time ? time > o.time : order > o.order; }
  };
  std::vector<char> values_;
  std::vector<std::vector<std::function<void()>>> watchers_;
  std::priority_queue<Event> events_;
  double time_ = 0;
  long order_ = 0, count_ = 0;
};

// A flip-flop: takes over d at each rising edge of the clock. `reset` (if there is one) sets it to 0.
inline void flip_flop(Digital& g, Digital::Signal clock, Digital::Signal d, Digital::Signal q, double delay, std::ptrdiff_t reset = -1) {
  g.watch(clock, [&g, clock, d, q, delay, reset] {
    if (g[clock] && !(reset >= 0 && g[static_cast<std::size_t>(reset)])) g.set(q, g[d], delay);
  });
  if (reset >= 0)
    g.watch(static_cast<std::size_t>(reset), [&g, q, delay, reset] {
      if (g[static_cast<std::size_t>(reset)]) g.set(q, false, delay);
    });
}
inline void inverter(Digital& g, Digital::Signal in, Digital::Signal out, double delay) {
  g.watch(in, [&g, in, out, delay] { g.set(out, !g[in], delay); });
}
inline void and_gate(Digital& g, Digital::Signal a, Digital::Signal b, Digital::Signal out, double delay) {
  const auto update = [&g, a, b, out, delay] { g.set(out, g[a] && g[b], delay); };
  g.watch(a, update);
  g.watch(b, update);
}

class Mixed {
 public:
  Mixed(Circuit circuit, const TransientOptions& options) : circuit_(std::move(circuit)), options_(options), analog_(circuit_, options) {}
  Digital digital;

  // Digital to analog: the voltage source with this name follows the signal, between `low` and `high`, within `edge` seconds.
  void drive(const std::string& source, Digital::Signal s, double low, double high, double edge) {
    for (Element& e : circuit_.elements)
      if (e.name == source) {
        const double v = digital[s] ? high : low;
        e.source = {"ramp", {v, v, 0, edge}};
        digital.watch(s, [this, &e, s, low, high, edge] {
          const double t = digital.time(), from = at_time(e.source, t, 0);
          e.source.numbers = {from, digital[s] ? high : low, t, edge};
          analog_.add_corner(t + edge);
          changed_ = true;
        });
        return;
      }
    throw std::runtime_error("no source named '" + source + "'");
  }
  // Analog to digital: the signal is 1 while the voltage of this node is above the threshold.
  void sense(const std::string& node, double threshold, Digital::Signal s) {
    const auto found = std::find(circuit_.nodes.begin(), circuit_.nodes.end(), node);
    if (found == circuit_.nodes.end()) throw std::runtime_error("no node named '" + node + "'");
    senses_.push_back({static_cast<std::size_t>(found - circuit_.nodes.begin()), threshold, s, false});
  }

  // `each` is called after every analog step.
  void run(const std::function<void(double, const std::vector<double>&)>& each = {}) {
    analog_.begin();
    for (Sense& s : senses_) {
      s.above = analog_.now()[s.node] > s.threshold;
      digital.set_at(s.signal, s.above, 0);
    }
    while (analog_.time() < options_.stop * (1 - 1e-12)) {
      changed_ = false;
      digital.run_until(analog_.time());
      if (changed_) analog_.corner_now();
      const auto before = analog_.save();
      const std::vector<double> x = analog_.now();
      const double from = analog_.time(), limit = std::min(digital.next(), options_.stop);
      analog_.step(limit);
      ++steps;
      // Did a voltage cross its threshold? Then go back, and take a step that ends exactly there.
      for (int attempt = 0; go_back && attempt < 8; ++attempt) {
        const double crossing = first_crossing(x, from);
        if (crossing > analog_.time() - 1e-16) break;
        analog_.restore(before);
        analog_.step(std::max(crossing, from + 1e-16));
        ++went_back;
      }
      for (Sense& s : senses_) {
        const double v = analog_.now()[s.node];
        const bool above = s.above ? v > s.threshold - 1e-6 : v >= s.threshold - 1e-6;  // it may stop a tiny bit too early
        const bool rising = v > x[s.node];
        const bool now = std::abs(v - s.threshold) < 1e-5 ? rising : above;
        if (now != s.above) {
          s.above = now;
          digital.set_at(s.signal, now, analog_.time());
        }
      }
      if (each) each(analog_.time(), analog_.now());
    }
    digital.run_until(options_.stop);
  }
  Transient& result() { return analog_.result(); }
  long steps = 0, went_back = 0;
  bool go_back = true;  // false: a crossing is only noticed at the end of the step

 private:
  struct Sense {
    std::size_t node;
    double threshold;
    Digital::Signal signal;
    bool above;
  };
  // The time of the first crossing in the last step, from a straight line between both ends
  double first_crossing(const std::vector<double>& x, double from) const {
    double first = 1e300;
    for (const Sense& s : senses_) {
      const double a = x[s.node] - s.threshold, b = analog_.now()[s.node] - s.threshold;
      if (std::abs(b) < 1e-5 || (b > 0) == s.above) continue;
      if ((a > 0) == (b > 0)) continue;
      first = std::min(first, from + (analog_.time() - from) * a / (a - b));
    }
    return first;
  }

  Circuit circuit_;
  TransientOptions options_;
  TransientSolver analog_;
  std::vector<Sense> senses_;
  bool changed_ = false;
};
