#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "check.hpp"
#include "circuit/pll_mixed.hpp"

void events() {
  Digital g;
  const auto a = g.signal(), b = g.signal(true), both = g.signal(), clock = g.signal(), q = g.signal(), nq = g.signal(true);
  and_gate(g, a, b, both, 2);
  g.set(a, true, 5);
  g.run_until(6.9);
  CHECK(!g[both]);
  g.run_until(7);
  CHECK(g[both]);
  flip_flop(g, clock, nq, q, 0.1);  // changes at each rising edge
  inverter(g, q, nq, 0.1);
  int rising = 0;
  g.watch(q, [&] { rising += g[q]; });
  for (int i = 0; i < 16; ++i) g.set(clock, i % 2 == 0, 1 + i);
  g.run_until(100);
  CHECK(rising == 4);
}

// A gate charges a capacitor and switches 0.6 RC after the threshold: each half period is known exactly.
void one_gate() {
  TransientOptions o;
  o.stop = 20e-6, o.tolerance = 1e-5;
  Mixed m(read_netlist("t\nvg g 0 1\nr1 g c 1k\nc1 c 0 1n\nr2 c 0 1g\n"), o);
  const auto above = m.digital.signal(), gate = m.digital.signal(true);
  inverter(m.digital, above, gate, 0.6e-6);
  m.sense("c", 0.5, above);
  m.drive("vg", gate, 0, 1, 1e-12);
  std::vector<double> times;
  m.digital.watch(above, [&] { times.push_back(m.digital.time()); });
  m.run();
  // From 0.5 V up for 0.6 RC, then down to 0.5 V again
  const double top = 1 - 0.5 * std::exp(-0.6), half = (0.6 + std::log(top / 0.5)) * 1e-6;
  CHECK(times.size() > 15);
  for (std::size_t i = 3; i < times.size(); ++i) CHECK(std::abs(times[i] - times[i - 1] - half) < 1e-9);
}

void pll() {
  TransientOptions o;
  o.stop = 0.4e-6, o.max_step = 50e-12, o.tolerance = 1e-3;
  const PllCircuit p;
  Mixed m(read_netlist(pll_netlist(p)), o);
  const PllSignals s = connect_pll(m, p.pump);
  double last = 0, period = 0;
  m.digital.watch(s.divided, [&] {
    if (m.digital[s.divided]) period = m.digital.time() - last, last = m.digital.time();
  });
  m.run();
  CHECK(std::abs(period - 12.5e-9) < 5e-12);
}

int main() {
  events();
  one_gate();
  pll();
  std::puts("mixed: OK");
}
