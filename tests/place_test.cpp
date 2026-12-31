#include <fstream>
#include <sstream>

#include "check.hpp"
#include "circuit/route.hpp"
#include "circuit/timing.hpp"

static Design load(const char* file) {
  std::ifstream in(std::string(LAYOUT) + "/" + file);
  CHECK(in);
  return read_gates(in);
}

static bool one_gate_per_place(const Design& d, const Placement& at, int side) {
  std::set<std::pair<double, double>> places;
  for (std::size_t c = d.pads; c < d.cells.size(); ++c) {
    if (at[c].x < 0 || at[c].y < 0 || at[c].x >= side || at[c].y >= side) return false;
    if (at[c].x != std::floor(at[c].x) || at[c].y != std::floor(at[c].y)) return false;
    if (!places.insert({at[c].x, at[c].y}).second) return false;
  }
  return true;
}

// The springs are a circuit of resistors. So our circuit simulator has to find the same places, as voltages.
static void springs_are_resistors(const Design& d, int side) {
  Placement at = place_pads(d, side);
  const Placement pads = at;
  pull(d, at, side, 1e-9);
  for (const bool horizontal : {true, false}) {
    std::string s = "springs\n";
    int r = 0;
    for (std::size_t n = 0; n < d.nets.size(); ++n)
      for (const Pin& p : d.nets[n].pins) s += "r" + std::to_string(r++) + " net" + std::to_string(n) + " cell" + std::to_string(p.cell) + " 1\n";
    for (std::size_t c = 0; c < d.pads; ++c) s += "v" + std::to_string(c) + " cell" + std::to_string(c) + " 0 " + std::to_string(horizontal ? pads[c].x : pads[c].y) + "\n";
    const Solution v = operating_point(read_netlist(s));
    for (std::size_t c = d.pads; c < d.cells.size(); ++c) {
      const auto k = std::find(v.names.begin(), v.names.end(), "v(cell" + std::to_string(c) + ")") - v.names.begin();
      CHECK(std::abs(v.values[static_cast<std::size_t>(k)] - (horizontal ? at[c].x : at[c].y)) < 1e-5);
    }
  }
}

static void placement(const Design& d) {
  const int side = side_for(d);
  std::mt19937 random(7);
  Placement bad = place_pads(d, side), good = bad;
  place_randomly(d, bad, side, random);
  CHECK(one_gate_per_place(d, bad, side));
  pull(d, good, side);
  spread(d, good, side);
  CHECK(one_gate_per_place(d, good, side));
  const double before = wire_length(d, good);
  CHECK(before < 0.6 * wire_length(d, bad));
  Annealer a(d, good, side, random);
  for (int i = 0; i < 20000; ++i) a.step(0.5, side);
  CHECK(std::abs(a.length - wire_length(d, good)) < 1e-6);  // the sum of all changes is right
  anneal(d, good, side, random, 1.0);
  CHECK(one_gate_per_place(d, good, side));
  CHECK(wire_length(d, good) < 0.9 * before);
}

static void routing(const Design& d) {
  const int side = side_for(d);
  std::mt19937 random(7);
  Placement at = place_pads(d, side);
  place_randomly(d, at, side, random);
  Router router(d, at, side, 4);
  CHECK(router.run(40));
  Routing r = router.result();
  CHECK(mistake(r).empty());
  const Wires w = measure(r);
  CHECK(static_cast<double>(w.total) > 0.9 * wire_length(d, at) * tracks);
  // The check has to notice a missing piece, and two nets that touch.
  std::size_t k = 0;
  while (r.pieces[k].empty()) ++k;
  const auto piece = r.pieces[k].back();
  r.pieces[k].pop_back();
  CHECK(!mistake(r).empty());
  r.pieces[k].push_back(piece);
  CHECK(mistake(r).empty());
  r.pieces[k + 1].push_back(piece);
  CHECK(!mistake(r).empty());
}

static void timing(const Design& d) {
  const Library simple{{"inv", {{1, 2}, {0, 0}}}, {"nand", {{3, 5}, {0, 0}}}};
  std::istringstream chain("input a\noutput y\ninv b a\nnand y b a\n");
  const Path p = longest_path(read_gates(chain), simple, {0, 0, 0});
  CHECK(std::abs(p.delay - 6) < 1e-12 && p.nets.size() == 3);  // b falls after 1, y rises 5 later: longer than 2 + 3
  const Library library = measure_library();
  const std::vector<double> none(d.nets.size(), 5e-15), more(d.nets.size(), 8e-15);
  CHECK(longest_path(d, library, more).delay > longest_path(d, library, none).delay);
}

int main() {
  std::istringstream unknown("xor a b c\n"), loose("output y\ninv b a\ninput a\n");
  for (std::istringstream* s : {&unknown, &loose}) {
    bool refused = false;
    try {
      read_gates(*s);
    } catch (const std::runtime_error&) {
      refused = true;
    }
    CHECK(refused);
  }
  const Design adder = load("adder.gates");
  CHECK(adder.cells.size() - adder.pads == 42 && adder.pads == 13);
  springs_are_resistors(adder, side_for(adder));
  placement(adder);
  placement(load("mult8.gates"));
  routing(adder);
  timing(adder);
  std::puts("place: ok");
}
