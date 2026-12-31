// How steady is the clock of the PLL? Measures the periods of the oscillator after it has locked.
//   build/pll_noise           what happens if crossings aren't searched exactly, and what the supply does
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "circuit/pll_mixed.hpp"

// Board, package and chip: a power delivery network. A digital block takes 50 mA for 1 ns, every 5 ns, from 500 ns on.
std::string pdn(const char* decoupling) {
  return "vreg reg 0 1.2\nrboard reg b1 5m\nlboard b1 board 5n\ncboard board b2 10u\nrcb b2 0 2m\n"
         "lpackage board p1 0.5n\nrpackage p1 pads 5m\nrgrid pads vdd 10m\ncdecap vdd d1 " + std::string(decoupling) + "\nrdecap d1 0 20m\n"
         "iblock vdd 0 pulse(0 50m 500n 0.1n 0.1n 0.9n 5n)\n";
}

struct Result {
  double rms, worst, dip;
};
Result measure(const char* name, const std::string& supply, bool go_back, double tolerance, bool print) {
  TransientOptions o;
  o.stop = 0.8e-6, o.max_step = 50e-12, o.tolerance = tolerance;
  PllCircuit p;
  p.supply = supply;
  Mixed m(read_netlist(pll_netlist(p)), o);
  m.go_back = go_back;
  const PllSignals s = connect_pll(m, p.pump);
  std::vector<double> edges;
  m.digital.watch(s.clock, [&] {
    if (m.digital[s.clock]) edges.push_back(m.digital.time());
  });
  std::size_t vdd = 0, control = 0;
  double low = 1e9, high = 0;
  m.run([&](double t, const std::vector<double>& x) {
    if (!vdd) {
      const auto& n = m.result().names;
      vdd = static_cast<std::size_t>(std::find(n.begin(), n.end(), "v(vdd)") - n.begin());
      control = static_cast<std::size_t>(std::find(n.begin(), n.end(), "v(ctl)") - n.begin());
    }
    if (t > 0.5e-6) low = std::min(low, x[vdd]), high = std::max(high, x[vdd]);
    if (print && t > 0.49e-6 && t < 0.53e-6) std::printf("wave %.5f %.5f %.5f\n", t * 1e9, x[vdd], x[control]);
  });
  std::vector<double> periods;
  for (std::size_t i = 1; i < edges.size(); ++i)
    if (edges[i - 1] > 0.55e-6) periods.push_back(edges[i] - edges[i - 1]);
  double mean = 0, square = 0, worst = 0;
  for (const double x : periods) mean += x / static_cast<double>(periods.size());
  for (const double x : periods) square += (x - mean) * (x - mean) / static_cast<double>(periods.size()), worst = std::max(worst, std::abs(x - mean));
  std::printf("%-34s %.5f GHz, period %.3f ps, rms %.3f ps, worst %.3f ps, supply %.1f ... %.1f mV, %ld steps, %ld back\n", name, 1e-9 / mean, mean * 1e12, std::sqrt(square) * 1e12, worst * 1e12, low * 1e3, high * 1e3, m.steps, m.went_back);
  if (print)
    for (std::size_t i = 1; i < edges.size(); ++i)
      if (edges[i] > 0.49e-6 && edges[i] < 0.53e-6) std::printf("edge %.5f %.4f\n", edges[i] * 1e9, (edges[i] - edges[i - 1]) * 1e12);
  return {std::sqrt(square), worst, high - low};
}

int main(int argc, char**) {
  const bool print = argc > 1;
  const std::string ideal = "vdd vdd 0 1.2\n";
  measure("exact crossings", ideal, true, 1e-3, false);
  measure("crossings at the end of a step", ideal, false, 1e-3, false);
  measure("the same, 10 times less error", ideal, false, 1e-4, false);
  measure("supply through a PDN, 100 pF", pdn("100p"), true, 1e-3, print);
  measure("supply through a PDN, 1 nF", pdn("1n"), true, 1e-3, print);
  measure("supply through a PDN, 10 nF", pdn("10n"), true, 1e-3, print);
}
