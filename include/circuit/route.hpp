#pragma once
// Connects the pins of the placed gates with wires that don't touch each other.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/place-and-route
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#include "circuit/place.hpp"

constexpr int tracks = 6;  // a gate is 6 x 6 squares of the grid

struct Grid {
  int width, height, layers;  // even layers run left and right, odd ones up and down

  std::size_t size() const { return static_cast<std::size_t>(width * height * layers); }
  int index(int x, int y, int layer) const { return (layer * height + y) * width + x; }
  int x(int i) const { return i % width; }
  int y(int i) const { return i / width % height; }
  int layer(int i) const { return i / width / height; }

  template <class F>
  void neighbours(int i, F f) const {  // f(neighbour, is it a via?)
    const int a = x(i), b = y(i), l = layer(i);
    if (l % 2 == 0) {
      if (a > 0) f(i - 1, false);
      if (a + 1 < width) f(i + 1, false);
    } else {
      if (b > 0) f(i - width, false);
      if (b + 1 < height) f(i + width, false);
    }
    if (l > 0) f(i - width * height, true);
    if (l + 1 < layers) f(i + width * height, true);
  }
};

struct Routing {
  Grid grid;
  std::vector<std::vector<int>> pins;   // for each net, the squares that have to be connected
  std::vector<std::vector<std::pair<int, int>>> pieces;  // for each net, pairs of neighbouring squares
  std::vector<int> conflicts;           // after each round, the squares with two or more nets
  long looked_at = 0;                   // squares, over all searches
};

// Where a pin is inside its gate. The pins are in the lowest layer.
inline int pin_square(const Grid& g, const Design& d, const Placement& at, const Pin& p) {
  const int x = static_cast<int>(at[p.cell].x + 1) * tracks, y = static_cast<int>(at[p.cell].y + 1) * tracks;
  if (p.cell < d.pads) return g.index(x + 2, y + 2, 0);
  constexpr int where[3][2] = {{4, 2}, {1, 1}, {2, 4}};
  return g.index(x + where[p.number][0], y + where[p.number][1], 0);
}

class Router {
 public:
  double via = 3;  // a via costs as much as three squares

  Router(const Design& d, const Placement& at, int side, int layers) {
    out_.grid = {(side + 2) * tracks, (side + 2) * tracks, layers};
    const std::size_t n = out_.grid.size();
    used_.assign(n, 0), past_.assign(n, 0), best_.assign(n, 0), from_.assign(n, -1), seen_.assign(n, 0), pin_of_.assign(n, -1);
    for (std::size_t k = 0; k < d.nets.size(); ++k) {
      out_.pins.emplace_back();
      for (const Pin& p : d.nets[k].pins) {
        const int s = pin_square(out_.grid, d, at, p);
        out_.pins.back().push_back(s);
        pin_of_[at_(s)] = static_cast<int>(k);
      }
    }
    out_.pieces.resize(d.nets.size());
    squares_.resize(d.nets.size());
  }

  // Lets the nets negotiate: at first, they may cross. Then a square with two nets gets more expensive every round.
  bool run(int most_rounds) {
    for (int round = 0; round < most_rounds; ++round) {
      for (std::size_t k = 0; k < out_.pins.size(); ++k) {
        const bool conflict = std::any_of(squares_[k].begin(), squares_[k].end(), [&](int s) { return used_[at_(s)] > 1; });
        if (round > 0 && !conflict) continue;
        remove(k);
        connect(k);
      }
      int conflicts = 0;
      for (std::size_t s = 0; s < used_.size(); ++s)
        if (used_[s] > 1) ++conflicts, past_[s] += 1;
      out_.conflicts.push_back(conflicts);
      if (conflicts == 0) return true;
      now_ *= 1.5;
    }
    return false;
  }

  const Routing& result() const { return out_; }

 private:
  static std::size_t at_(int s) { return static_cast<std::size_t>(s); }

  double cost(int s) const { return (1 + past_[at_(s)]) * (1 + now_ * used_[at_(s)]); }

  void remove(std::size_t net) {
    for (const int s : squares_[net]) --used_[at_(s)];
    squares_[net].clear();
    out_.pieces[net].clear();
  }

  // Starts with the first pin. Again and again, looks for the cheapest way from what's connected to the next pin.
  void connect(std::size_t net) {
    std::vector<int>& mine = squares_[net];
    mine = {out_.pins[net][0]};
    std::vector<int> open(out_.pins[net].begin() + 1, out_.pins[net].end());
    const Grid& g = out_.grid;
    const auto apart = [&](int a, int b) { return std::abs(g.x(a) - g.x(b)) + std::abs(g.y(a) - g.y(b)); };
    while (!open.empty()) {
      const auto next = std::min_element(open.begin(), open.end(), [&](int a, int b) { return apart(a, mine[0]) < apart(b, mine[0]); });
      const int goal = *next;
      open.erase(next);
      int s = search(static_cast<int>(net), mine, goal);
      while (from_[at_(s)] != s) {
        mine.push_back(s);
        out_.pieces[net].push_back({from_[at_(s)], s});
        s = from_[at_(s)];
      }
    }
    for (const int s : mine) ++used_[at_(s)];
  }

  // Dijkstra's algorithm, with the distance to the goal on top (A*), so that it searches in the right direction.
  int search(int net, const std::vector<int>& starts, int goal) {
    const Grid& g = out_.grid;
    ++search_;
    using Entry = std::pair<double, int>;  // cost so far + distance to the goal, square
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> queue;
    const auto rest = [&](int s) { return std::abs(g.x(s) - g.x(goal)) + std::abs(g.y(s) - g.y(goal)); };
    const auto reach = [&](int s, int from, double c) {
      if (seen_[at_(s)] == search_ && best_[at_(s)] <= c) return;
      seen_[at_(s)] = search_, best_[at_(s)] = c, from_[at_(s)] = from;
      queue.push({c + rest(s), s});
    };
    for (const int s : starts) reach(s, s, 0);
    while (!queue.empty()) {
      const auto [estimate, s] = queue.top();
      queue.pop();
      if (estimate > best_[at_(s)] + rest(s)) continue;  // a cheaper way was found since
      ++out_.looked_at;
      if (s == goal) return s;
      g.neighbours(s, [&](int t, bool is_via) {
        if (pin_of_[at_(t)] >= 0 && pin_of_[at_(t)] != net) return;  // the pin of another net
        reach(t, s, best_[at_(s)] + (is_via ? via : 1) * cost(t));
      });
    }
    throw std::runtime_error("a pin can't be reached");
  }

  Routing out_;
  std::vector<int> used_, from_, pin_of_;
  std::vector<double> past_, best_;
  std::vector<long> seen_;
  std::vector<std::vector<int>> squares_;
  long search_ = 0;
  double now_ = 0.5;
};

struct Wires {
  std::vector<int> length;  // for each net, in squares
  long total = 0, vias = 0;
};
inline Wires measure(const Routing& r) {
  Wires w;
  for (const auto& net : r.pieces) {
    int length = 0;
    for (const auto& [a, b] : net) r.grid.layer(a) == r.grid.layer(b) ? ++length : static_cast<int>(++w.vias);
    w.length.push_back(length);
    w.total += length;
  }
  return w;
}

// Looks at the result as if it came from somebody else: empty if every net is connected and no two nets touch.
inline std::string mistake(const Routing& r) {
  std::vector<int> owner(r.grid.size(), -1), group(r.grid.size());
  for (std::size_t s = 0; s < group.size(); ++s) group[s] = static_cast<int>(s);
  const auto root = [&](int s) {
    while (group[static_cast<std::size_t>(s)] != s) s = group[static_cast<std::size_t>(s)];
    return s;
  };
  for (std::size_t k = 0; k < r.pins.size(); ++k) {
    const auto take = [&](int s) {
      int& o = owner[static_cast<std::size_t>(s)];
      if (o >= 0 && o != static_cast<int>(k)) return false;
      o = static_cast<int>(k);
      return true;
    };
    for (const int s : r.pins[k])
      if (!take(s)) return "a pin has a second net";
    for (const auto& [a, b] : r.pieces[k]) {
      if (!take(a) || !take(b)) return "two nets touch";
      bool neighbours = false;
      r.grid.neighbours(a, [&](int t, bool) { neighbours |= t == b; });
      if (!neighbours) return "a wire jumps";
      group[static_cast<std::size_t>(root(a))] = root(b);
    }
    for (const int s : r.pins[k])
      if (root(s) != root(r.pins[k][0])) return "a net is not connected";
  }
  return "";
}
