// Calculates the voltages of a circuit at rest.
//   build/op circuit.cir            all unknowns
//   build/op --matrix circuit.cir   the equations, too
#include <cstdio>
#include <exception>
#include <fstream>
#include <iterator>

#include "circuit/stamp.hpp"

int main(int argc, char** argv) try {
  const bool matrix = argc == 3 && std::string(argv[1]) == "--matrix";
  if (argc != 2 && !matrix) return std::puts("usage: op [--matrix] circuit.cir"), 1;
  std::ifstream in(argv[argc - 1], std::ios::binary);
  if (!in) throw std::runtime_error(std::string("can't open ") + argv[argc - 1]);
  const std::string file{std::istreambuf_iterator<char>(in), {}};
  const Circuit c = read_netlist(file);
  for (const std::string& p : problems(c)) std::fprintf(stderr, "warning: %s\n", p.c_str());

  const Solution s = operating_point(c);
  if (matrix) {
    const Equations& e = s.last;
    for (std::size_t j = 1; j < e.system.n; ++j) std::printf("%12s", e.unknowns[j].c_str());
    std::puts("");
    for (std::size_t i = 1; i < e.system.n; ++i) {
      for (std::size_t j = 1; j < e.system.n; ++j) std::printf("%12.4g", e.system.at(i, j));
      std::printf("   | %.4g\n", e.system.b[i]);
    }
    std::printf("%d %s\n", s.rounds, s.rounds == 1 ? "round" : "rounds");
  }
  for (std::size_t i = 1; i < s.names.size(); ++i) std::printf("%s = %.9e\n", s.names[i].c_str(), s.values[i]);
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
