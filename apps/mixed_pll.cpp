// The PLL with an oscillator of transistors, and digital gates.
//   build/mixed_pll [seconds] [--stats | --level1]
// Without --stats, it prints at each edge of the divided signal: time, control voltage, mean frequency
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "circuit/pll_mixed.hpp"

int main(int argc, char** argv) {
  TransientOptions o;
  o.stop = argc > 1 ? std::atof(argv[1]) : 1e-6;
  o.max_step = 50e-12;
  o.tolerance = 1e-3;
  const bool stats = argc > 2 && !std::strcmp(argv[2], "--stats");
  PllCircuit p;
  if (argc > 2 && !std::strcmp(argv[2], "--level1")) {  // transistors that ngspice knows, too, for a comparison
    p.transistors = ".model n nmos (level=1 vto=0.25 kp=100u lambda=0.1)\n.model p pmos (level=1 vto=-0.25 kp=50u lambda=0.1)\n";
    p.load = 20;
  }
  Mixed m(read_netlist(pll_netlist(p)), o);
  const PllSignals s = connect_pll(m, p.pump);
  std::size_t ctl = 0;
  double last = 0, control = 0;
  m.digital.watch(s.divided, [&] {
    if (!m.digital[s.divided]) return;
    const double t = m.digital.time();
    if (!stats && last > 0) std::printf("%.6f %.6f %.6f\n", t * 1e9, control, 16e-9 / (t - last));
    last = t;
  });
  const auto t0 = std::chrono::steady_clock::now();
  m.run([&](double, const std::vector<double>& x) {
    if (!ctl)
      while (m.result().names[ctl] != "v(ctl)") ++ctl;
    control = x[ctl];
  });
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (stats) std::printf("%ld analog steps, %ld times back, %ld digital events, %.2f s\n", m.steps, m.went_back, m.digital.count(), seconds);
}
