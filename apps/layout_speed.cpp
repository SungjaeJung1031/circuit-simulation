// How much slower does a circuit get by its wires? Compares a bad placement with a good one.
//   build/layout_speed [--netlist name] layout/adder.gates
// With --netlist, writes name-none.cir, name-random.cir and name-good.cir: all transistors, and a capacitor for each wire.
#include <cstdio>
#include <exception>
#include <fstream>
#include <string>

#include "circuit/route.hpp"
#include "circuit/timing.hpp"

constexpr double square = 0.28;           // um, so that a gate is 1.7 x 1.7 um
constexpr double wire_farad = 0.2e-15;    // per um

int main(int argc, char** argv) try {
  std::string file, netlist;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--netlist" && i + 1 < argc) netlist = argv[++i];
    else file = a;
  }
  std::ifstream in(file);
  if (!in) throw std::runtime_error("usage: layout_speed [--netlist name] circuit.gates");
  const Design d = read_gates(in);
  const Library library = measure_library();
  // How many farads is one gate behind a wire? As many as slow down the gate before it by the same time.
  const auto two = gate_delay("nand", 5e-15, 2);
  const GateDelay& nand = library.at("nand");
  double input = 0;
  for (const std::size_t k : {0u, 1u}) input += ((two[k] - nand.fixed[k]) / nand.per_farad[k] - 5e-15) / 4;
  for (const auto& [kind, g] : library)
    std::printf("%-4s falls in %.1f ps + %.2f ps per fF, rises in %.1f ps + %.2f ps per fF\n", kind.c_str(), g.fixed[0] * 1e12, g.per_farad[0] * 1e-3, g.fixed[1] * 1e12, g.per_farad[1] * 1e-3);
  std::printf("an input of a gate counts as %.1f fF\n", input * 1e15);

  const int side = side_for(d);
  for (const std::string how : {"none", "random", "good"}) {
    std::mt19937 random(1);
    Placement at = place_pads(d, side);
    std::vector<double> wire(d.nets.size());
    double um = 0;
    if (how != "none") {
      if (how == "random") place_randomly(d, at, side, random);
      else pull(d, at, side), spread(d, at, side), anneal(d, at, side, random, 1.0);
      std::vector<double> length(d.nets.size());
      Router router(d, at, side, 4);
      // A bad placement of a large circuit can't be connected at all. Then the box has to do as an estimate.
      if (d.cells.size() < 100 || how == "good") {
        if (!router.run(30)) throw std::runtime_error("no way to connect everything");
        const Wires w = measure(router.result());
        for (std::size_t n = 0; n < length.size(); ++n) length[n] = w.length[n];
      } else {
        for (std::size_t n = 0; n < length.size(); ++n) length[n] = box_length(d, at, n) * tracks;
      }
      for (std::size_t n = 0; n < length.size(); ++n) wire[n] = length[n] * square * wire_farad, um += length[n] * square;
    }
    std::vector<double> load = wire;
    for (std::size_t n = 0; n < load.size(); ++n)
      for (const Pin& p : d.nets[n].pins)
        if (p.number > 0) load[n] += input;
        else if (d.cells[p.cell].kind == "output") load[n] += 2e-15;
    const Path path = longest_path(d, library, load);
    std::printf("%-7s %8.0f um of wire, slowest path %6.0f ps through %zu gates\n", how.c_str(), um, path.delay * 1e12, path.nets.size() - 1);

    if (netlist.empty()) continue;
    std::ofstream out(netlist + "-" + how + ".cir");
    out << "gates with wires\n" << transistor_models << gate_circuits;
    for (std::size_t c = d.pads; c < d.cells.size(); ++c) {
      out << 'x' << c;
      for (const std::size_t n : d.cells[c].nets) out << ' ' << d.nets[n].name;
      out << " vdd " << d.cells[c].kind << '\n';
    }
    for (std::size_t n = 0; n < wire.size(); ++n)
      if (wire[n] > 0) out << 'c' << n << ' ' << d.nets[n].name << " 0 " << wire[n] << '\n';
    for (std::size_t c = 0; c < d.pads; ++c)
      if (d.cells[c].kind == "output") out << "co" << c << ' ' << d.nets[d.cells[c].nets[0]].name << " 0 2f\n";
  }
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
