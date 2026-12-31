// What a block really takes from its supply: a flip-flop with clocked transistors, and a few gates behind it.
//   build/clocked_current > current.txt     time in ps, clock, output of the flip-flop, current from VDD in uA
#include <algorithm>
#include <cstdio>
#include <string>

#include "circuit/timing.hpp"

int main() {
  std::string s = "a flip-flop that changes with every clock\n" + transistor_models;
  // An inverter that only works while the clock lets it: two more transistors between VDD, the output and VSS
  s += ".subckt clocked y a on off vdd\nmp1 u a vdd vdd p w=1.2u l=90n\nmp2 y off u vdd p w=1.2u l=90n\nmn2 y on d 0 n w=0.6u l=90n\nmn1 d a 0 0 n w=0.6u l=90n\n.ends\n"
       ".subckt inv y a vdd\nmp y a vdd vdd p w=0.6u l=90n\nmn y a 0 0 n w=0.3u l=90n\n.ends\n";
  s += "vdd vdd 0 1.2\nvc clk 0 pulse(0 1.2 1n 50p 50p 2.45n 5n)\nxc clkb clk vdd inv\nxd clki clkb vdd inv\n";
  // The first half takes the value while the clock is 0, the second one hands it on when the clock rises.
  s += "x1 m n1 clkb clki vdd clocked\ncm m 0 2f\nx2 q m clki clkb vdd clocked\ncq q 0 2f\nx3 n1 q vdd inv\n";
  for (int i = 1; i <= 6; ++i) s += "xg" + std::to_string(i) + " n" + std::to_string(i + 1) + " n" + std::to_string(i) + " vdd inv\ncg" + std::to_string(i) + " n" + std::to_string(i) + " 0 3f\n";
  s += "ikick 0 q pulse(0 50u 10p 10p 10p 100p)\n";
  TransientOptions o;
  o.stop = 22e-9, o.max_step = 20e-12;
  const Transient r = transient(read_netlist(s), o);
  const auto k = [&](const char* n) { return static_cast<std::size_t>(std::find(r.names.begin(), r.names.end(), n) - r.names.begin()); };
  const std::size_t clock = k("v(clk)"), q = k("v(q)"), current = k("i(vdd)");
  for (std::size_t i = 0; i < r.times.size(); ++i) std::printf("%.2f %.4f %.4f %.3f\n", r.times[i] * 1e12, r.values[i][clock], r.values[i][q], -r.values[i][current] * 1e6);
}
