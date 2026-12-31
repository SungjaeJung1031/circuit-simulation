#pragma once
// How long does a signal need from the inputs to the outputs, if the gates and the lengths of the wires are known?
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/place-and-route
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "circuit/place.hpp"
#include "circuit/transient.hpp"

// The two gates, made of the transistors of the post on transistor models: a channel of 90 nm, and a supply of 1.2 V.
inline const std::string transistor_models = R"(.model n nmos (level=100 vto=0.3697 kp=5.881e-4 n=1.087 vc=0.9117 sigma=0.04859 theta=1.539 lambda=0.7423 gamma=0.0525 phi=0.8 tox=3n cov=1.144n cj=0.9n)
.model p pmos (level=100 vto=-0.378 kp=2.443e-4 n=1.1 vc=2.032 sigma=0.04556 theta=1.018 lambda=0.806 gamma=0.0523 phi=0.8 tox=3n cov=1.144n cj=0.9n)
)";
inline const std::string gate_circuits = R"(.subckt inv y a vdd
mp y a vdd vdd p w=0.6u l=90n
mn y a 0 0 n w=0.3u l=90n
.ends
.subckt nand y a b vdd
mp1 y a vdd vdd p w=0.6u l=90n
mp2 y b vdd vdd p w=0.6u l=90n
mn1 y a m 0 n w=0.6u l=90n
mn2 m b 0 0 n w=0.6u l=90n
.ends
vdd vdd 0 1.2
)";

// The times at which a node crosses 0.6 V, half of the supply.
struct Crossing {
  double time;
  bool up;
};
inline std::vector<Crossing> crossings(const Transient& r, const std::string& node) {
  const auto found = std::find(r.names.begin(), r.names.end(), "v(" + node + ")");
  if (found == r.names.end()) throw std::runtime_error("no node " + node);
  const auto k = static_cast<std::size_t>(found - r.names.begin());
  std::vector<Crossing> out;
  for (std::size_t i = 1; i < r.times.size(); ++i) {
    const double a = r.values[i - 1][k] - 0.6, b = r.values[i][k] - 0.6;
    if ((a < 0) != (b < 0)) out.push_back({r.times[i - 1] + (r.times[i] - r.times[i - 1]) * a / (a - b), b >= 0});
  }
  return out;
}

struct GateDelay {
  std::array<double, 2> fixed{}, per_farad{};  // when the output falls [0], and when it rises [1]
};
using Library = std::map<std::string, GateDelay>;

// Simulates one gate with a load, driven by another gate. Returns the delay for a falling and a rising output.
inline std::array<double, 2> gate_delay(const std::string& kind, double load, int gates_behind = 0) {
  std::string s = "one gate\n" + transistor_models + gate_circuits + "vin a 0 pwl(0 0 1n 0 1.05n 1.2 3n 1.2 3.05n 0)\n";
  s += "x0 c a vdd vdd nand\nx1 in c vdd vdd nand\nx2 y in " + std::string(kind == "nand" ? "vdd " : "") + "vdd " + kind + "\ncin in 0 2f\n";
  s += "cload y 0 " + std::to_string(load * 1e15 + 1e-3) + "f\n";
  for (int i = 0; i < gates_behind; ++i) s += "xl" + std::to_string(i) + " z" + std::to_string(i) + " y vdd vdd nand\n";
  TransientOptions o;
  o.stop = 5e-9;
  const Transient r = transient(read_netlist(s), o);
  const auto in = crossings(r, "in"), out = crossings(r, "y");
  if (in.size() != 2 || out.size() != 2) throw std::runtime_error("the gate didn't switch");
  return {out[0].time - in[0].time, out[1].time - in[1].time};
}

// A straight line through two simulations: delay = fixed + per_farad * load.
inline Library measure_library() {
  Library out;
  for (const std::string kind : {"inv", "nand"}) {
    const auto a = gate_delay(kind, 5e-15), b = gate_delay(kind, 20e-15);
    for (const std::size_t k : {0u, 1u}) {
      out[kind].per_farad[k] = (b[k] - a[k]) / 15e-15;
      out[kind].fixed[k] = a[k] - out[kind].per_farad[k] * 5e-15;
    }
  }
  return out;
}

struct Path {
  double delay = 0;
  std::vector<std::size_t> nets;  // from an input to an output
};

// The latest time at which each net can change. `load` is the capacitance of each net, in farads.
// Both gates turn the signal around: a rising input makes the output fall.
inline Path longest_path(const Design& d, const Library& library, const std::vector<double>& load) {
  struct Latest {
    std::array<double, 2> time{-1, -1};  // -1: not known yet
    std::array<std::size_t, 2> from{};
  };
  std::vector<Latest> latest(d.nets.size());
  const auto find = [&](const auto& self, std::size_t net, std::size_t rising) -> double {
    double& time = latest[net].time[rising];
    if (time >= 0) return time;
    const Cell& gate = d.cells[d.nets[net].pins[0].cell];
    if (gate.kind == "input") return time = 0;
    double last = -1;
    for (std::size_t k = 1; k < gate.nets.size(); ++k)
      if (const double t = self(self, gate.nets[k], 1 - rising); t > last) last = t, latest[net].from[rising] = gate.nets[k];
    const GateDelay& g = library.at(gate.kind);
    return time = last + g.fixed[rising] + g.per_farad[rising] * load[net];
  };
  Path out;
  std::size_t net = 0, rising = 0;
  for (std::size_t n = 0; n < d.nets.size(); ++n)
    for (const std::size_t r : {0u, 1u})
      if (const double t = find(find, n, r); t > out.delay) out.delay = t, net = n, rising = r;
  for (;; net = latest[net].from[rising], rising = 1 - rising) {
    out.nets.insert(out.nets.begin(), net);
    if (d.cells[d.nets[net].pins[0].cell].kind == "input") return out;
  }
}
