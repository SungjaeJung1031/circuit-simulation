// The oscillator with a divider by 16: once with digital flip-flops, once with 108 more transistors.
#include <chrono>
#include <cstdio>
#include <string>

#include "circuit/pll_mixed.hpp"

int main() {
  std::string ring = "ring\n" + std::string(kTransistors) + "vdd vdd 0 1.2\nvc ring 0 0.66\n";
  for (int i = 0; i < 5; ++i) {
    const std::string k = std::to_string(i), a = " r" + k, y = " r" + std::to_string((i + 1) % 5);
    ring += "mp" + k + y + a + " ring ring p w=4u l=90n\nmn" + k + y + a + " 0 0 n w=2u l=90n\nc" + k + "r" + a + " 0 8f\n";
  }
  ring += "ikick 0 r0 pulse(0 100u 20p 5p 5p 50p)\n";
  // Six NAND gates make a flip-flop that changes at the rising edge. Two inverters bring the clock to the full supply.
  std::string divider = ring +
      ".subckt inv a y vdd\nmp y a vdd vdd p w=2u l=90n\nmn y a 0 0 n w=1u l=90n\n.ends\n"
      ".subckt nand2 a b y vdd\nmp1 y a vdd vdd p w=2u l=90n\nmp2 y b vdd vdd p w=2u l=90n\nmn1 y a m 0 n w=2u l=90n\nmn2 m b 0 0 n w=2u l=90n\n.ends\n"
      ".subckt nand3 a b c y vdd\nmp1 y a vdd vdd p w=2u l=90n\nmp2 y b vdd vdd p w=2u l=90n\nmp3 y c vdd vdd p w=2u l=90n\nmn1 y a m 0 n w=3u l=90n\nmn2 m b k 0 n w=3u l=90n\nmn3 k c 0 0 n w=3u l=90n\n.ends\n"
      ".subckt half clk q vdd\nx1 n4 n2 n1 vdd nand2\nx2 n1 clk n2 vdd nand2\nx3 n2 clk n4 n3 vdd nand3\nx4 n3 nq n4 vdd nand2\nx5 n2 nq q vdd nand2\nx6 q n3 nq vdd nand2\n.ends\n"
      "xb1 r0 b vdd inv\nxb2 b c0 vdd inv\nxd1 c0 c1 vdd half\nxd2 c1 c2 vdd half\nxd3 c2 c3 vdd half\nxd4 c3 c4 vdd half\n";
  for (const bool digital : {true, false}) {
    TransientOptions o;
    o.stop = 40e-9, o.max_step = 50e-12, o.tolerance = 1e-3;
    const Circuit c = read_netlist(digital ? ring : divider);
    std::size_t transistors = 0;
    for (const Element& e : c.elements) transistors += e.kind == 'm';
    Mixed m(c, o);
    const auto clock = m.digital.signal();
    auto in = clock;
    if (digital) {
      m.sense("r0", 0.3, clock);
      for (int i = 0; i < 4; ++i) {
        const auto q = m.digital.signal(), nq = m.digital.signal(true);
        flip_flop(m.digital, in, nq, q, 20e-12), inverter(m.digital, q, nq, 20e-12), in = q;
      }
    } else {
      m.sense("c4", 0.6, clock);
    }
    double first = 0, last = 0;
    int edges = 0;
    m.digital.watch(in, [&] {
      if (!m.digital[in]) return;
      if (m.digital.time() > 5e-9) (edges++ ? last : first) = m.digital.time();
    });
    const auto t0 = std::chrono::steady_clock::now();
    m.run();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s: %zu transistors, %zu nodes, %ld steps, %.2f s for 40 ns, divided period %.4f ns\n", digital ? "digital divider   " : "transistor divider", transistors, c.nodes.size() - 1, m.steps, seconds, (last - first) / (edges - 1) * 1e9);
  }
}
