#pragma once
// Gives every gate of a circuit a place on the chip, so that the wires get short.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/place-and-route
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <istream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Cell {
  std::string kind;               // "inv", "nand", or "input" and "output" for a pad at the border
  std::vector<std::size_t> nets;  // the output first, then the inputs
};

struct Pin {
  std::size_t cell, number;  // the place in Cell::nets
};

struct Net {
  std::string name;
  std::vector<Pin> pins;  // the gate that drives it comes first
};

struct Design {
  std::vector<Cell> cells;  // the pads first, then the gates
  std::vector<Net> nets;
  std::size_t pads = 0;
};

// One line per gate: "nand out in in", "inv out in", "input name", "output name".
inline Design read_gates(std::istream& in) {
  Design d;
  std::vector<Cell> gates;
  std::map<std::string, std::size_t> places;
  for (std::string line; std::getline(in, line);) {
    std::istringstream text(line);
    Cell c;
    if (!(text >> c.kind)) continue;
    for (std::string name; text >> name;) {
      const auto [place, fresh] = places.try_emplace(name, d.nets.size());
      if (fresh) d.nets.push_back({name, {}});
      c.nets.push_back(place->second);
    }
    const std::size_t want = c.kind == "nand" ? 3 : c.kind == "inv" ? 2 : c.kind == "input" || c.kind == "output" ? 1 : 0;
    if (c.nets.size() != want) throw std::runtime_error("can't read: " + line);
    (want == 1 ? d.cells : gates).push_back(std::move(c));
  }
  d.pads = d.cells.size();
  d.cells.insert(d.cells.end(), gates.begin(), gates.end());
  for (std::size_t c = 0; c < d.cells.size(); ++c)
    for (std::size_t k = 0; k < d.cells[c].nets.size(); ++k) {
      const bool drives = k == 0 && d.cells[c].kind != "output";
      std::vector<Pin>& pins = d.nets[d.cells[c].nets[k]].pins;
      pins.insert(drives ? pins.begin() : pins.end(), Pin{c, k});
    }
  for (const Net& n : d.nets)
    if (n.pins.empty() || (n.pins[0].number != 0 || d.cells[n.pins[0].cell].kind == "output")) throw std::runtime_error("nothing drives " + n.name);
  return d;
}

struct Point {
  double x = 0, y = 0;
};
using Placement = std::vector<Point>;  // for each cell

// The chip has side x side places for gates. The pads are on a ring around them: inputs above, outputs below.
inline int side_for(const Design& d, double filled = 0.8) { return static_cast<int>(std::ceil(std::sqrt(static_cast<double>(d.cells.size() - d.pads) / filled))); }

inline Placement place_pads(const Design& d, int side) {
  Placement at(d.cells.size());
  for (const char* kind : {"input", "output"}) {
    std::vector<std::size_t> row;
    for (std::size_t c = 0; c < d.pads; ++c)
      if (d.cells[c].kind == kind) row.push_back(c);
    if (row.size() > static_cast<std::size_t>(side + 2)) throw std::runtime_error("too many pads for one side");
    for (std::size_t i = 0; i < row.size(); ++i)
      at[row[i]] = {std::round((static_cast<double>(i) + 0.5) * (side + 2) / static_cast<double>(row.size()) - 1.5), kind[0] == 'i' ? -1.0 : side};
  }
  return at;
}

// Half of the way around the smallest box that contains all pins of the net.
inline double box_length(const Design& d, const Placement& at, std::size_t net) {
  double left = 1e9, right = -1e9, top = 1e9, bottom = -1e9;
  for (const Pin& p : d.nets[net].pins) {
    left = std::min(left, at[p.cell].x), right = std::max(right, at[p.cell].x);
    top = std::min(top, at[p.cell].y), bottom = std::max(bottom, at[p.cell].y);
  }
  return right - left + bottom - top;
}
inline double wire_length(const Design& d, const Placement& at) {
  double sum = 0;
  for (std::size_t n = 0; n < d.nets.size(); ++n) sum += box_length(d, at, n);
  return sum;
}

inline void place_randomly(const Design& d, Placement& at, int side, std::mt19937& random) {
  std::vector<Point> free;
  for (int y = 0; y < side; ++y)
    for (int x = 0; x < side; ++x) free.push_back({static_cast<double>(x), static_cast<double>(y)});
  std::shuffle(free.begin(), free.end(), random);
  for (std::size_t c = d.pads; c < d.cells.size(); ++c) at[c] = free[c - d.pads];
}

// Every pin is a spring between its gate and the middle of its net. Everything moves until nothing pulls any more.
// Returns the number of rounds.
inline int pull(const Design& d, Placement& at, int side, double tolerance = 1e-4) {
  for (std::size_t c = d.pads; c < d.cells.size(); ++c) at[c] = {side / 2.0, side / 2.0};
  std::vector<Point> middle(d.nets.size());
  for (int round = 1;; ++round) {
    for (std::size_t n = 0; n < d.nets.size(); ++n) {
      middle[n] = {};
      for (const Pin& p : d.nets[n].pins) middle[n].x += at[p.cell].x, middle[n].y += at[p.cell].y;
      const double count = static_cast<double>(d.nets[n].pins.size());
      middle[n].x /= count, middle[n].y /= count;
    }
    double moved = 0;
    for (std::size_t c = d.pads; c < d.cells.size(); ++c) {
      Point sum;
      for (const std::size_t n : d.cells[c].nets) sum.x += middle[n].x, sum.y += middle[n].y;
      const double count = static_cast<double>(d.cells[c].nets.size());
      sum.x /= count, sum.y /= count;
      moved = std::max({moved, std::abs(sum.x - at[c].x), std::abs(sum.y - at[c].y)});
      at[c] = sum;
    }
    if (moved < tolerance) return round;
  }
}

// The springs leave many gates almost on top of each other. Cuts the chip into halves again and again,
// and shares out the gates in their order, until every place has at most one.
inline void spread(Placement& at, std::vector<std::size_t> gates, int x, int y, int w, int h) {
  if (gates.empty()) return;
  if (w == 1 && h == 1) {
    at[gates.at(0)] = {static_cast<double>(x), static_cast<double>(y)};
    return;
  }
  const bool wide = w >= h;
  std::sort(gates.begin(), gates.end(), [&](std::size_t a, std::size_t b) { return wide ? at[a].x < at[b].x : at[a].y < at[b].y; });
  const int half = (wide ? w : h) / 2;
  const double share = static_cast<double>(half) / (wide ? w : h);
  std::size_t n = static_cast<std::size_t>(std::lround(share * static_cast<double>(gates.size())));
  const std::size_t room = static_cast<std::size_t>(half * (wide ? h : w)), other = static_cast<std::size_t>(w * h) - room;
  n = std::min(n, room);
  if (gates.size() - n > other) n = gates.size() - other;
  const auto cut = gates.begin() + static_cast<std::ptrdiff_t>(n);
  spread(at, {gates.begin(), cut}, x, y, wide ? half : w, wide ? h : half);
  spread(at, {cut, gates.end()}, wide ? x + half : x, wide ? y : y + half, wide ? w - half : w, wide ? h : h - half);
}
inline void spread(const Design& d, Placement& at, int side) {
  std::vector<std::size_t> gates;
  for (std::size_t c = d.pads; c < d.cells.size(); ++c) gates.push_back(c);
  spread(at, gates, 0, 0, side, side);
}

// Swaps gates at random. At first, it often accepts longer wires too, later hardly ever.
struct Annealer {
  const Design& d;
  Placement& at;
  int side;
  std::mt19937& random;
  std::vector<std::size_t> owner;  // which gate is at a place; 0 cells.size() for none
  double length = 0;
  long tried = 0, accepted = 0;

  Annealer(const Design& design, Placement& placement, int chip_side, std::mt19937& r) : d(design), at(placement), side(chip_side), random(r) {
    owner.assign(static_cast<std::size_t>(side * side), d.cells.size());
    for (std::size_t c = d.pads; c < d.cells.size(); ++c) owner[place_of(at[c])] = c;
    length = wire_length(d, at);
  }

  std::size_t place_of(const Point& p) const { return static_cast<std::size_t>(p.y * side + p.x); }

  // One try: moves a gate to a place at most `reach` away. If there's another gate, they swap. Returns the change.
  bool step(double temperature, int reach) {
    const std::size_t a = std::uniform_int_distribution<std::size_t>(d.pads, d.cells.size() - 1)(random);
    const Point from = at[a];
    const auto near = [&](double v) { return static_cast<double>(std::uniform_int_distribution<int>(std::max(0, static_cast<int>(v) - reach), std::min(side - 1, static_cast<int>(v) + reach))(random)); };
    const double x = near(from.x), y = near(from.y);
    const Point to{x, y};
    const std::size_t b = owner[place_of(to)];
    if (a == b) return false;
    touched_.assign(d.cells[a].nets.begin(), d.cells[a].nets.end());
    if (b < d.cells.size()) touched_.insert(touched_.end(), d.cells[b].nets.begin(), d.cells[b].nets.end());
    std::sort(touched_.begin(), touched_.end());
    touched_.erase(std::unique(touched_.begin(), touched_.end()), touched_.end());

    double change = 0;
    for (const std::size_t n : touched_) change -= box_length(d, at, n);
    at[a] = to;
    if (b < d.cells.size()) at[b] = from;
    for (const std::size_t n : touched_) change += box_length(d, at, n);
    ++tried;
    if (change <= 0 || std::uniform_real_distribution<double>()(random) < std::exp(-change / temperature)) {
      std::swap(owner[place_of(from)], owner[place_of(to)]);
      length += change;
      ++accepted;
      return true;
    }
    at[a] = from;
    if (b < d.cells.size()) at[b] = to;
    return false;
  }

 private:
  std::vector<std::size_t> touched_;
};

inline long anneal(const Design& d, Placement& at, int side, std::mt19937& random, double temperature, double effort = 10) {
  Annealer a(d, at, side, random);
  const long tries = static_cast<long>(effort * std::pow(static_cast<double>(d.cells.size() - d.pads), 4.0 / 3));
  double reach = side;
  for (; temperature > 0.01; temperature *= 0.9) {
    const long before = a.accepted;
    for (long i = 0; i < tries; ++i) a.step(temperature, static_cast<int>(reach));
    // Best is a reach at which a bit less than half of the tries are accepted.
    reach = std::clamp(reach * (0.56 + static_cast<double>(a.accepted - before) / static_cast<double>(tries)), 1.0, static_cast<double>(side));
  }
  return a.tried;
}
