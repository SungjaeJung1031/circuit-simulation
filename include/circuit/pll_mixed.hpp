#pragma once
// A PLL from 80 MHz to 1.28 GHz. The oscillator is made of transistors, the filter of R and C. Detector and divider are digital.
#include <string>

#include "circuit/mixed.hpp"

inline const char* const kTransistors =
    ".model n nmos (level=100 vto=0.3697 kp=5.881e-4 n=1.087 vc=0.9117 sigma=0.04859 theta=1.539 lambda=0.7423 gamma=0.0525 phi=0.8 tox=3n cov=1.144n cj=0.9n)\n"
    ".model p pmos (level=100 vto=-0.378 kp=2.443e-4 n=1.1 vc=2.032 sigma=0.04556 theta=1.018 lambda=0.806 gamma=0.0523 phi=0.8 tox=3n cov=1.144n cj=0.9n)\n";

struct PllCircuit {
  std::string supply = "vdd vdd 0 1.2\n";  // anything that makes the node vdd
  std::string transistors = kTransistors;
  double load = 8;  // of each inverter in the ring, in fF
  double r = 3.4e3, c1 = 19e-12, c2 = 1e-12, pump = 50e-6;
};

inline std::string pll_netlist(const PllCircuit& p) {
  std::string s = "a pll, the analog side\n" + p.transistors + p.supply;
  s += "iup vdd ctl 0\nidown ctl 0 0\n";  // the pump: both are switched by the digital side
  s += "r1 ctl a " + std::to_string(p.r) + "\nc1 a 0 " + std::to_string(p.c1 * 1e12) + "p\nc2 ctl 0 " + std::to_string(p.c2 * 1e12) + "p\n";
  s += "vstart start 0 0.9\nrstart start ctl 10meg\n";  // where it begins, and a little leakage
  s += "mf vdd ctl ring 0 n w=20u l=90n\ncr ring 0 200f\n";  // gives the ring its current
  for (int i = 0; i < 5; ++i) {
    const std::string k = std::to_string(i), a = " r" + k, y = " r" + std::to_string((i + 1) % 5);
    s += "mp" + k + y + a + " ring ring p w=4u l=90n\nmn" + k + y + a + " 0 0 n w=2u l=90n\nc" + k + "r" + a + " 0 " + std::to_string(p.load) + "f\n";
  }
  return s + "ikick 0 r0 pulse(0 100u 20p 5p 5p 50p)\n";
}

struct PllSignals {
  Digital::Signal reference, clock, divided, up, down;
};
// The digital side: the reference, four flip-flops that divide by 16, and the detector of two more
inline PllSignals connect_pll(Mixed& m, double pump, double period = 12.5e-9) {
  Digital& g = m.digital;
  const double delay = 20e-12;
  PllSignals s{g.signal(), g.signal(), 0, g.signal(), g.signal()};
  g.watch(s.reference, [&g, s, period] { g.set(s.reference, !g[s.reference], period / 2); });
  g.set(s.reference, true, 1e-9);

  Digital::Signal in = s.clock;
  for (int i = 0; i < 4; ++i) {
    const Digital::Signal q = g.signal(), not_q = g.signal(true);
    flip_flop(g, in, not_q, q, delay);
    inverter(g, q, not_q, delay);
    in = q;
  }
  s.divided = in;

  const Digital::Signal one = g.signal(true), reset = g.signal();
  flip_flop(g, s.reference, one, s.up, delay, static_cast<std::ptrdiff_t>(reset));
  flip_flop(g, s.divided, one, s.down, delay, static_cast<std::ptrdiff_t>(reset));
  and_gate(g, s.up, s.down, reset, delay);

  m.sense("r0", 0.3, s.clock);
  m.drive("iup", s.up, 0, pump, 20e-12);
  m.drive("idown", s.down, 0, pump, 20e-12);
  return s;
}
