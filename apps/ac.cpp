// The answer of a circuit to a wave of size 1 from one source, for many frequencies.
//   build/ac circuit.cir source node from to points     (points per factor of 10)
#include <cstdio>
#include <exception>
#include <fstream>
#include <iterator>
#include <string>

#include "circuit/ac.hpp"

int main(int argc, char** argv) try {
  if (argc != 7) return std::puts("usage: ac circuit.cir source node from to points"), 1;
  std::ifstream in(argv[1], std::ios::binary);
  if (!in) throw std::runtime_error("can't open " + std::string(argv[1]));
  const std::string text{std::istreambuf_iterator<char>(in), {}};
  const Circuit c = read_netlist(text);
  const AcAnalysis a(c);
  const std::size_t node = a.number(argv[3]);
  const double from = std::stod(argv[4]), to = std::stod(argv[5]), points = std::stod(argv[6]);
  std::puts("frequency size degrees");
  for (int k = 0;; ++k) {
    const double f = from * std::pow(10, k / points);
    if (f > to * (1 + 1e-9)) break;
    const Complex v = a.at(f, argv[2])[node];
    std::printf("%.9g %.9g %.6f\n", f, std::abs(v), std::arg(v) * 180 / 3.14159265358979);
  }
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
