#pragma once
// From the wires of a layout to resistors and capacitors.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/parasitics
#include <array>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "circuit/field.hpp"
#include "circuit/route.hpp"

inline constexpr double copper = 0.025;  // ohm um, more than in a thick piece, since the wires are so thin

inline double ohm_per_um(const WireShape& w) { return copper / (w.width * w.thickness); }

// A long wire as many short pieces. Each has a resistor, and half of its capacitance at each end.
// `beside` are the wires next to it: "p" is the name of the first one, its nodes have the same numbers.
inline std::string wire_netlist(const std::string& name, double um, double ohm, double ground, const std::vector<std::pair<std::string, double>>& beside, int pieces) {
  std::string s;
  const auto node = [&](const std::string& n, int i) { return n + std::to_string(i); };
  for (int i = 0; i <= pieces; ++i) {
    const double part = um / pieces * (i == 0 || i == pieces ? 0.5 : 1);
    if (i > 0) s += "r" + node(name, i) + " " + node(name, i - 1) + " " + node(name, i) + " " + std::to_string(ohm * um / pieces) + "\n";
    s += "c" + node(name, i) + " " + node(name, i) + " 0 " + std::to_string(ground * part) + "f\n";
    for (const auto& [other, c] : beside) s += "cc" + name + node(other, i) + " " + node(name, i) + " " + node(other, i) + " " + std::to_string(c * part) + "f\n";
  }
  return s;
}

struct NetParasitics {
  double ground = 0;                       // fF
  std::map<std::size_t, double> coupling;  // to other nets, fF
  double elmore = 0;                       // ps, to the slowest pin, only for the wire itself
  double total(double factor = 1) const {
    double sum = ground;
    for (const auto& [net, c] : coupling) sum += factor * c;
    return sum;
  }
};

// Looks at every piece of every wire: is there another wire on the track beside it?
inline std::vector<NetParasitics> extract_wires(const Routing& r, const WireShape& shape, double square) {
  const Grid& g = r.grid;
  std::vector<int> owner(g.size() * 2, -1);  // for each square and direction (0: to the next one) the net of the wire
  const auto slot = [&](int s) -> int& { return owner[static_cast<std::size_t>(s)]; };
  for (std::size_t k = 0; k < r.pieces.size(); ++k)
    for (const auto& [a, b] : r.pieces[k])
      if (g.layer(a) == g.layer(b)) slot(std::min(a, b)) = static_cast<int>(k);

  const std::array<WireCapacitance, 3> table{wire_capacitance(shape, 0), wire_capacitance(shape, 1), wire_capacitance(shape, 2)};
  const double ohm = ohm_per_um(shape) * square;
  std::vector<NetParasitics> out(r.pieces.size());
  for (std::size_t k = 0; k < r.pieces.size(); ++k) {
    std::map<int, std::vector<std::pair<int, double>>> next;  // the tree of the net, with the capacitance of each piece
    for (const auto& [a, b] : r.pieces[k]) {
      double c = 0;
      if (g.layer(a) == g.layer(b)) {
        const int s = std::min(a, b);
        const bool flat = g.layer(a) % 2 == 0;
        std::vector<std::size_t> beside;
        for (const int d : {-1, 1}) {
          const int track = (flat ? g.y(s) : g.x(s)) + d;
          if (track < 0 || track >= (flat ? g.height : g.width)) continue;
          const int o = slot(flat ? s + d * g.width : s + d);
          if (o >= 0 && o != static_cast<int>(k)) beside.push_back(static_cast<std::size_t>(o));
        }
        const WireCapacitance& w = table[beside.size()];
        out[k].ground += w.ground * square;
        for (const std::size_t o : beside) out[k].coupling[o] += w.neighbour * square;
        c = w.total(static_cast<int>(beside.size())) * square;
      }
      next[a].push_back({b, c}), next[b].push_back({a, c});
    }
    // Elmore's delay: each resistor, times all the capacitance behind it.
    const auto behind = [&](const auto& self, int s, int from) -> double {
      double sum = 0;
      for (const auto& [t, c] : next[s])
        if (t != from) sum += c + self(self, t, s);
      return sum;
    };
    const auto walk = [&](const auto& self, int s, int from, double time) -> void {
      out[k].elmore = std::max(out[k].elmore, time);
      for (const auto& [t, c] : next[s])
        if (t != from) self(self, t, s, time + (c > 0 ? ohm : 0) * (c / 2 + behind(behind, t, s)) * 1e-3);
    };
    walk(walk, r.pins[k][0], -1, 0);
  }
  return out;
}
