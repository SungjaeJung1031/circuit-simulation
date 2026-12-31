#pragma once
// From a list of elements to a matrix, and from there to the voltages (modified nodal analysis).
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/stamping
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "circuit/compact.hpp"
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

// A capacitor in one time step of the length h (backward Euler). `before` is its voltage one step ago.
inline void stamp_capacitor(System& s, std::size_t p, std::size_t q, double c, double h, double before) {
  stamp_conductance(s, p, q, c / h);
  stamp_current(s, p, q, -c / h * before);
}

// An inductor in one time step. Its current is the unknown k, and `before` is this current one step ago.
inline void stamp_inductor(System& s, std::size_t p, std::size_t q, std::size_t k, double l, double h, double before) {
  stamp_voltage(s, p, q, k, -l / h * before);
  s.at(k, k) -= l / h;
}

// Gaussian elimination. Returns x, or the number of a column without a usable pivot in `failed`.
inline std::vector<double> solve(System s, std::size_t& failed) {
  const std::size_t n = s.n;
  failed = 0;
  for (std::size_t k = 1; k < n; ++k) {
    std::size_t best = k;
    for (std::size_t i = k + 1; i < n; ++i)
      if (std::abs(s.at(i, k)) > std::abs(s.at(best, k))) best = i;
    // Rows of amplifiers have large numbers beside the diagonal. If those are taken as pivots, the last
    // pivots become the product of all gains, and look like 0. So the diagonal is kept if it isn't too small.
    if (std::abs(s.at(k, k)) >= 1e-3 * std::abs(s.at(best, k))) best = k;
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

// The value of a source at the time t. `edge` is used where SPICE has no rise or fall time given.
inline double at_time(const Source& s, double t, double edge) {
  const std::vector<double>& n = s.numbers;
  const auto get = [&](std::size_t i, double otherwise) { return i < n.size() ? n[i] : otherwise; };
  if (s.shape == "sin") {
    const double since = t - get(3, 0);
    return since < 0 ? n[0] : n[0] + get(1, 0) * std::sin(2 * 3.14159265358979323846 * get(2, 0) * since) * std::exp(-since * get(4, 0));
  }
  if (s.shape == "pulse") {
    double since = t - get(2, 0);
    if (since < 0) return n[0];
    if (get(6, 0) > 0) since = std::fmod(since, n[6]);
    const double low = n[0], high = get(1, 0), rise = get(3, 0) > 0 ? n[3] : edge, fall = get(4, 0) > 0 ? n[4] : edge, width = get(5, 1e300);
    if (since < rise) return low + (high - low) * since / rise;
    if (since < rise + width) return high;
    if (since < rise + width + fall) return high + (low - high) * (since - rise - width) / fall;
    return low;
  }
  if (s.shape == "ramp") {  // set from outside: from n[0] to n[1], beginning at n[2], within n[3]
    return t <= n[2] ? n[0] : t >= n[2] + n[3] ? n[1] : n[0] + (n[1] - n[0]) * (t - n[2]) / n[3];
  }
  if (s.shape == "pwl") {
    std::size_t i = 0;
    while (i + 2 < n.size() && t >= n[i + 2]) i += 2;
    if (t <= n[0] || i + 2 >= n.size()) return n[i + 1];
    return n[i + 1] + (n[i + 3] - n[i + 1]) * (t - n[i]) / (n[i + 2] - n[i]);
  }
  return n[0];
}

inline double at_start(const Source& s) {  // the value of a source before anything moves
  return s.shape == "pwl" ? s.numbers[1] : s.numbers[0];
}

// A curved element, replaced by a straight line at the present voltages:
// current = I0 + g * v, where g is the slope. For a transistor, there are slopes for several voltages.
struct Diode {
  double current, g;
};
inline Diode diode(double v, double is, double nvt) {
  const double e = std::exp(v / nvt);
  return {is * (e - 1), is * e / nvt};
}

struct MosfetModel {
  double beta;    // kp * w / l
  double vto;     // the gate voltage at which it begins to conduct
  double lambda;  // how much the current still rises with the drain voltage
  double gamma, phi;  // how the body shifts vto
};
struct Mosfet {
  double current;       // from drain to source
  double gm, gds, gmb;  // its slope against the voltages of gate, drain and body
};
// The oldest model of SPICE ("level 1"), for vds >= 0. All voltages are measured from the source.
inline Mosfet mosfet(double vgs, double vds, double vbs, const MosfetModel& m) {
  double root = std::sqrt(m.phi);
  root = vbs <= 0 ? std::sqrt(m.phi - vbs) : std::max(0.0, root - vbs / (2 * root));
  const double over = vgs - (m.vto + m.gamma * (root - std::sqrt(m.phi)));
  if (over <= 0) return {0, 0, 0, 0};  // off
  const double rise = 1 + m.lambda * vds, body = root > 0 ? m.gamma / (2 * root) : 0;
  Mosfet out{};
  if (over <= vds) {  // saturated: the drain has almost no influence
    out.gm = m.beta * over * rise;
    out.gds = m.beta / 2 * over * over * m.lambda;
    out.current = m.beta / 2 * over * over * rise;
  } else {  // conducts like a resistor that the gate controls
    out.gm = m.beta * vds * rise;
    out.gds = m.beta * ((over - vds) * rise + (over - vds / 2) * vds * m.lambda);
    out.current = m.beta * (over - vds / 2) * vds * rise;
  }
  out.gmb = out.gm * body;
  return out;
}

// A current from p to q that is controlled by the voltage between two other nodes.
inline void stamp_controlled(System& s, std::size_t p, std::size_t q, std::size_t plus, std::size_t minus, double g) {
  s.at(p, plus) += g;
  s.at(p, minus) -= g;
  s.at(q, plus) -= g;
  s.at(q, minus) += g;
}

struct Equations {
  System system;
  std::vector<std::string> unknowns;  // "v(in)", ..., then "i(v1)", ...
};

inline constexpr double gmin = 1e-12;  // a tiny conductance, so that a transistor that is off leaves no gap

// A transistor at the present voltages, seen from its source.
struct Seen {
  std::size_t drain, gate, source, body;  // drain and source are exchanged if the current runs backward
  double sign, vgs, vds, vbs;             // a PMOS (sign -1) is an NMOS with all voltages turned around
};
inline Seen look_at(const Element& e, bool pmos, const std::vector<double>& x) {
  const double sign = pmos ? -1 : 1;
  std::size_t drain = e.nodes[0], source = e.nodes[2];
  if (sign * (x[drain] - x[source]) < 0) std::swap(drain, source);
  return {drain, e.nodes[1], source, e.nodes[3], sign, sign * (x[e.nodes[1]] - x[source]), sign * (x[drain] - x[source]), sign * (x[e.nodes[3]] - x[source])};
}

// Makes the equations at rest: no voltage changes, so a capacitor is a gap and an inductor a wire.
// Diodes and transistors are replaced by their straight lines at the voltages of the last round.
class Stamper {
 public:
  explicit Stamper(const Circuit& c) : c_(c), diodes_(c.elements.size()) {
    for (const std::string& name : c.nodes) unknowns_.push_back("v(" + name + ")");
    for (const Element& e : c.elements) {
      if (e.kind == 'v' || e.kind == 'l') unknowns_.push_back("i(" + e.name + ")");
      if (e.kind == 'd' || e.kind == 'm') check(e), curved_ = true;
      prepared_.push_back(e.kind == 'm' ? prepare(e) : Prepared{});  // looks up all parameters once
    }
  }
  bool curved() const { return curved_; }
  bool limited() const { return limited_; }  // was a diode held back in this round?
  std::size_t size() const { return unknowns_.size(); }

  // From now on, the sources have their values at the time t.
  void set_time(double t, double edge) { time_ = t, edge_ = edge; }

  // Only the model of level 100 knows its charges.
  bool has_charges(const Element& e) const { return prepared(e).charges; }
  // The charge at each end of a transistor, and how it changes with the voltage at each end; both in the order of the nodes
  struct Charges {
    std::array<double, 4> charge{};
    std::array<std::array<double, 4>, 4> slope{};
  };
  Charges charges(const Element& e, const std::vector<double>& x) const {
    const Seen t = look_at(e, prepared(e).pmos, x);
    const CompactResult r = compact(t.vgs, t.vds, t.vbs, prepared(e).compact);
    const std::size_t d = t.drain == e.nodes[0] && t.source == e.nodes[2] ? 0 : 2;  // the end that acts as the drain
    Charges out;
    const auto put = [&](std::size_t end, const Dual& q) {
      out.charge[end] = t.sign * q.value;
      out.slope[end][1] = q.slope[0];
      out.slope[end][d] = q.slope[1];
      out.slope[end][3] = q.slope[2];
      out.slope[end][2 - d] = -(q.slope[0] + q.slope[1] + q.slope[2]);
    };
    put(d, r.drain), put(1, r.gate), put(2 - d, r.source), put(3, r.body);
    return out;
  }

  // `x` holds the last solution. The sources can be turned down, 1 is their full value.
  Equations operator()(const std::vector<double>& x, double sources = 1) {
    System s(size() - 1);
    std::size_t branch = c_.nodes.size();
    limited_ = false;
    for (std::size_t i = 0; i < c_.elements.size(); ++i) {
      const Element& e = c_.elements[i];
      const auto& n = e.nodes;
      switch (e.kind) {
        case 'r': stamp_conductance(s, n[0], n[1], 1 / e.value); break;
        case 'i': stamp_current(s, n[0], n[1], sources * value(e.source)); break;
        case 'v': stamp_voltage(s, n[0], n[1], branch++, sources * value(e.source)); break;
        case 'l': stamp_voltage(s, n[0], n[1], branch++, 0); break;
        case 'c': break;
        case 'd': stamp_diode(s, e, x[n[0]] - x[n[1]], diodes_[i]); break;
        case 'm': stamp_mosfet(s, e, x); break;
        default: throw std::runtime_error("line " + std::to_string(e.line) + ": '" + e.name + "' can't be stamped");
      }
    }
    return {std::move(s), unknowns_};
  }

 private:
  double value(const Source& s) const { return time_ < 0 ? at_start(s) : at_time(s, time_, edge_); }
  static double get(const Parameters& p, const char* name, double otherwise) {
    const auto found = p.find(name);
    return found == p.end() ? otherwise : found->second;
  }
  // Refuses what would change the result without being calculated.
  void check(const Element& e) const {
    const Model& m = c_.models.at(e.model);
    const bool fits = e.kind == 'd' ? m.type == "d" : m.type == "nmos" || m.type == "pmos";
    if (!fits) throw std::runtime_error("line " + std::to_string(e.line) + ": '" + e.name + "' can't use a model of type '" + m.type + "'");
    if (const double level = get(m.parameters, "level", 1); level != 1 && level != 100) throw std::runtime_error("model '" + e.model + "': only level 1 and level 100 are known");
    for (const char* name : {"rs", "rd", "rsh", "nsub", "ld", "bv", "u0", "uo"})
      if (m.parameters.contains(name)) throw std::runtime_error("model '" + e.model + "': '" + name + "' isn't supported");
  }

  void stamp_diode(System& s, const Element& e, double v, double& last) {
    const Parameters& p = c_.models.at(e.model).parameters;
    const double is = get(p, "is", 1e-14), nvt = get(p, "n", 1) * 1.380649e-23 * 300.15 / 1.602176634e-19;
    // One volt more means e^38 times more current. So the voltage may only grow in small steps.
    const double critical = nvt * std::log(nvt / (std::sqrt(2) * is));
    if (v > critical && std::abs(v - last) > 2 * nvt) {
      v = last > 0 ? (1 + (v - last) / nvt > 0 ? last + nvt * std::log(1 + (v - last) / nvt) : critical) : critical;
      limited_ = true;
    }
    last = v;
    const Diode d = diode(v, is, nvt);
    stamp_conductance(s, e.nodes[0], e.nodes[1], d.g + gmin);
    stamp_current(s, e.nodes[0], e.nodes[1], d.current - d.g * v);
  }

  struct Prepared {
    bool pmos = false, charges = false;
    MosfetModel level1{};
    CompactModel compact{};
  };
  const Prepared& prepared(const Element& e) const { return prepared_[static_cast<std::size_t>(&e - c_.elements.data())]; }
  Prepared prepare(const Element& e) const {
    const Model& model = c_.models.at(e.model);
    const Parameters& p = model.parameters;
    const double w = get(e.parameters, "w", 1e-4), l = get(e.parameters, "l", 1e-4), sign = model.type == "pmos" ? -1 : 1;
    return {sign < 0,
            get(p, "level", 1) == 100,
            {get(p, "kp", 2e-5) * w / l, sign * get(p, "vto", 0), get(p, "lambda", 0), get(p, "gamma", 0), get(p, "phi", 0.6)},
            {w, l, sign * get(p, "vto", 0.4), get(p, "kp", 5e-4), get(p, "n", 1.2), get(p, "vc", 1e9), get(p, "sigma", 0), get(p, "theta", 0), get(p, "lambda", 0), get(p, "gamma", 0),
             get(p, "phi", 0.8), 3.9 * 8.8541878e-12 / get(p, "tox", 3e-9), get(p, "cov", 0), get(p, "cj", 0)}};
  }

  void stamp_mosfet(System& s, const Element& e, const std::vector<double>& x) {
    const Prepared& p = prepared(e);
    const auto [drain, gate, source, body, sign, vgs, vds, vbs] = look_at(e, p.pmos, x);
    Mosfet t{};
    if (p.charges) {
      const Dual i = compact(vgs, vds, vbs, p.compact).current;
      t = {i.value, i.slope[0], i.slope[1], i.slope[2]};
    } else {
      t = mosfet(vgs, vds, vbs, p.level1);
    }
    stamp_controlled(s, drain, source, gate, source, t.gm);
    stamp_controlled(s, drain, source, body, source, t.gmb);
    stamp_conductance(s, drain, source, t.gds);
    stamp_current(s, drain, source, sign * (t.current - t.gm * vgs - t.gds * vds - t.gmb * vbs));
    stamp_conductance(s, drain, body, gmin);
    stamp_conductance(s, source, body, gmin);
  }

  const Circuit& c_;
  std::vector<std::string> unknowns_;
  std::vector<Prepared> prepared_;
  std::vector<double> diodes_;  // the voltages at which the diodes were replaced
  double time_ = -1, edge_ = 0;  // at rest, there is no time
  bool curved_ = false, limited_ = false;
};

struct Solution {
  std::vector<std::string> names;
  std::vector<double> values;  // the first ones are the node voltages, beginning with 0 for ground
  Equations last;              // the equations of the last round
  int rounds = 1;
};

// Newton's method: replace all curves by lines, solve, and repeat until nothing changes any more.
inline Solution operating_point(const Circuit& c) {
  Stamper stamp(c);
  std::vector<double> x(stamp.size());
  int rounds = 0;
  double reach = 10;
  for (const Element& e : c.elements)
    if (e.kind == 'v') reach += std::abs(at_start(e.source));
  const auto settle = [&](double sources) {
    for (std::size_t i = 0; i < 200 + 4 * c.nodes.size(); ++i) {  // in a chain, one gate after the other settles
      Equations e = stamp(x, sources);
      ++rounds;
      std::size_t failed = 0;
      std::vector<double> next = solve(e.system, failed);
      if (failed) throw std::runtime_error("no unique solution: nothing determines " + e.unknowns[failed]);
      // A straight line can point far away. No voltage may jump further than the sources reach,
      // and if it still goes back and forth after 20 rounds, only in small steps.
      const double most = i < 20 ? reach : 0.3;
      if (stamp.curved())
        for (std::size_t k = 1; k < c.nodes.size(); ++k) next[k] = std::clamp(next[k], x[k] - most, x[k] + most);
      bool same = !stamp.limited();
      for (std::size_t k = 1; k < x.size(); ++k) same = same && std::abs(next[k] - x[k]) <= 1e-9 + 1e-9 * std::abs(next[k]);
      x = std::move(next);
      if (same || !stamp.curved()) return true;
    }
    return false;
  };
  if (!settle(1)) {  // too far from the start: turn the sources up slowly
    x.assign(x.size(), 0);
    for (int k = 1; k <= 20; ++k)
      if (!settle(k / 20.0)) throw std::runtime_error("the voltages don't settle");
  }
  Equations e = stamp(x);
  std::vector<std::string> names = e.unknowns;
  return {std::move(names), std::move(x), std::move(e), rounds};
}
