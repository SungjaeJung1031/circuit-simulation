// Places and connects a circuit, and then calculates what its wires really have: capacitance to the ground and to each other.
//   build/extract_wires layout/mult8.gates
#include <cstdio>
#include <exception>
#include <fstream>

#include "circuit/parasitics.hpp"
#include "circuit/timing.hpp"

int main(int argc, char** argv) try {
  constexpr double square = 0.28;  // um
  std::ifstream in(argc > 1 ? argv[1] : "");
  if (!in) throw std::runtime_error("usage: extract_wires circuit.gates");
  const Design d = read_gates(in);
  const int side = side_for(d);
  std::mt19937 random(1);
  Placement at = place_pads(d, side);
  pull(d, at, side), spread(d, at, side), anneal(d, at, side, random, 1.0);
  Router router(d, at, side, 2);
  if (!router.run(40)) throw std::runtime_error("no way to connect everything");
  const Wires w = measure(router.result());
  const auto nets = extract_wires(router.result(), WireShape{}, square);

  double ground = 0, together = 0, elmore = 0;
  for (const NetParasitics& n : nets) ground += n.ground, together += n.total(), elmore = std::max(elmore, n.elmore);
  const double um = static_cast<double>(w.total) * square;
  std::printf("%.0f um of wire: %.0f fF, %.3f per um, %.0f%% of it between wires\n", um, together, together / um, 100 * (1 - ground / together));
  std::printf("the resistance costs %.2f ps at most in one net\n", elmore);

  const Library library = measure_library();
  const auto slowest = [&](const char* what, auto farads) {
    std::vector<double> load(d.nets.size());
    for (std::size_t n = 0; n < load.size(); ++n) {
      load[n] = farads(n) * 1e-15;
      for (const Pin& p : d.nets[n].pins)
        if (p.number > 0) load[n] += 3.9e-15;  // the input of a gate, from build/layout_speed
        else if (d.cells[p.cell].kind == "output") load[n] += 2e-15;
    }
    std::printf("%-38s %5.0f ps\n", what, longest_path(d, library, load).delay * 1e12);
  };
  slowest("no wires", [](std::size_t) { return 0.0; });
  slowest("0.2 fF per um", [&](std::size_t n) { return w.length[n] * square * 0.2; });
  slowest("extracted, all neighbours go along", [&](std::size_t n) { return nets[n].total(0); });
  slowest("extracted, all neighbours are quiet", [&](std::size_t n) { return nets[n].total(1); });
  slowest("extracted, all neighbours go against it", [&](std::size_t n) { return nets[n].total(2); });
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
