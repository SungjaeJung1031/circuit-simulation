// Finds the circuit in a layout, and prints it as a netlist.
//   build/extract layout/nand.layout
#include <cstdio>
#include <exception>
#include <fstream>
#include <string>

#include "circuit/layout.hpp"

int main(int argc, char** argv) try {
  std::ifstream in(argc > 1 ? argv[1] : "");
  if (!in) throw std::runtime_error("usage: extract cell.layout");
  const Extracted e = Extractor(read_layout(in)).run();
  std::printf("* found in %s\n", argv[1]);
  int k = 0;
  for (const Device& d : e.devices) {
    const char* type = d.p ? "p" : "n";
    std::printf("m%d %s %s %s %s %s w=%gu l=%gu ad=%.4gp as=%.4gp pd=%gu ps=%gu\n", ++k, d.a.c_str(), d.gate.c_str(), d.b.c_str(), d.p ? "vdd" : "0", type, d.w, d.l, d.area[0], d.area[1], d.edge[0], d.edge[1]);
  }
  for (const auto& [net, m] : e.metal) std::printf("* metal of %s: %.4g um^2, edge %.4g um\n", net.c_str(), m.area, m.edge);
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
