// A PLL from 10 MHz to 160 MHz that is told to change to 170 MHz.
//   build/pll [resistor] [pump current]     prints the time in us, the control voltage and the frequency in MHz
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "circuit/pll.hpp"

int main(int argc, char** argv) {
  PllDesign d;
  if (argc > 1) d.r = std::atof(argv[1]);
  if (argc > 2) d.pump = std::atof(argv[2]);
  Pll pll(d, 16, 0);
  std::vector<PllPoint> out;
  pll.run(20e-6, out);
  pll.set_divider(17);
  pll.run(40e-6, out);
  for (const PllPoint& p : out) std::printf("%.4f %.9f %.6f %.6f\n", p.time * 1e6, p.control, p.frequency / 1e6, p.early * 1e9);
}
