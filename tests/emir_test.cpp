#include <cmath>
#include <numeric>
#include <string>

#include "check.hpp"
#include "circuit/ac.hpp"
#include "circuit/power_grid.hpp"

static bool near(double a, double b, double part) { return std::abs(a - b) <= part * std::abs(b); }

static void grid() {
  PowerGrid g(9, 25, 2, 0.9);
  for (std::size_t k = 0; k < g.load.size(); ++k) g.load[k] = 1e-3 * static_cast<double>(1 + k % 7);
  g.pad[g.at(0, 0)] = g.pad[g.at(6, 5)] = 1;
  g.solve();

  // The same grid as a netlist, solved with the matrix.
  std::string s = "a grid\n";
  for (std::size_t k = 0; k < g.wires.size(); ++k) s += "r" + std::to_string(k) + " n" + std::to_string(g.wires[k].a) + " n" + std::to_string(g.wires[k].b) + " " + std::to_string(1 / g.conductance(g.wires[k])) + "\n";
  for (std::size_t k = 0; k < g.load.size(); ++k) {
    s += "i" + std::to_string(k) + " n" + std::to_string(k) + " 0 " + std::to_string(g.load[k]) + "\n";
    if (g.pad[k]) s += "v" + std::to_string(k) + " n" + std::to_string(k) + " 0 1.2\n";
  }
  const Solution v = operating_point(read_netlist(s));
  for (std::size_t k = 0; k < g.load.size(); ++k) {
    const auto place = std::find(v.names.begin(), v.names.end(), "v(n" + std::to_string(k) + ")") - v.names.begin();
    CHECK(std::abs(1.2 - v.values[static_cast<std::size_t>(place)] - g.drop[k]) < 1e-5);  // the resistors are rounded in the text
  }

  // Everything that the gates take has to come through the pads.
  double through_pads = 0, taken = 0;
  for (const Segment& w : g.wires) through_pads += (g.pad[w.a] ? w.current : 0) - (g.pad[w.b] ? w.current : 0);
  for (std::size_t k = 0; k < g.load.size(); ++k) taken += g.pad[k] ? 0 : g.load[k];
  CHECK(near(through_pads, taken, 1e-6));

  const double before = g.worst_drop();
  for (Segment& w : g.wires) w.width *= 2;
  g.solve();
  CHECK(near(g.worst_drop(), before / 2, 1e-6));

  bool refused = false;
  try {
    PowerGrid(3, 25, 2, 0.9).solve();
  } catch (const std::runtime_error&) {
    refused = true;
  }
  CHECK(refused);
  CHECK(near(lifetime(2, 105), 0.25, 1e-9) && lifetime(1, 115) < 0.5 && lifetime(1, 85) > 4);
}

static void waves() {
  // 1 kilo-ohm and 1 pF: at 159 MHz, 1 / sqrt(2) is left, 45 degrees late.
  const Circuit low = read_netlist("a filter\nvin in 0 0\nr1 in out 1k\nc1 out 0 1p\n");
  const AcAnalysis a(low);
  const Complex v = a.at(1 / (2 * 3.14159265358979 * 1e-9), "vin")[a.number("out")];
  CHECK(near(std::abs(v), std::sqrt(0.5), 1e-9) && near(std::arg(v), -3.14159265358979 / 4, 1e-9));

  // A coil and a capacitor side by side: the highest impedance is at 1 / (2 pi sqrt(L C)).
  const Circuit swing = read_netlist("a swing\ni1 0 out 0\nl1 out a 0.5n\nr1 a 0 15m\nc1 out 0 1n\n");
  const AcAnalysis b(swing);
  double most = 0, where = 0;
  for (double f = 1e8; f < 1e9; f *= 1.0005)
    if (const double z = std::abs(b.at(f, "i1")[b.number("out")]); z > most) most = z, where = f;
  CHECK(near(where, 1 / (2 * 3.14159265358979 * std::sqrt(0.5e-9 * 1e-9)), 0.002));
  CHECK(near(most, 0.5e-9 / 1e-9 / 15e-3, 0.01));  // L / (R C)

  // The model with charges: at a low frequency, the gain of an inverter is the slope of its curve.
  const auto inverter = [](const std::string& in) {
    return read_netlist("an inverter\n.model n nmos (level=100 vto=0.37 kp=5.9e-4 n=1.09 vc=0.91 sigma=0.049 theta=1.5 lambda=0.74 gamma=0.05 phi=0.8 tox=3n cov=1.1n cj=0.9n)\n"
                        ".model p pmos (level=100 vto=-0.38 kp=2.4e-4 n=1.1 vc=2.0 sigma=0.046 theta=1.0 lambda=0.8 gamma=0.05 phi=0.8 tox=3n cov=1.1n cj=0.9n)\n"
                        "vdd vdd 0 1.2\nvin in 0 " + in + "\nmp out in vdd vdd p w=2u l=90n\nmn out in 0 0 n w=1u l=90n\ncl out 0 5f\n");
  };
  const auto out = [](const Circuit& c) {
    const Solution s = operating_point(c);
    return s.values[static_cast<std::size_t>(std::find(s.names.begin(), s.names.end(), "v(out)") - s.names.begin())];
  };
  const Circuit middle = inverter("0.55");
  const AcAnalysis c(middle);
  const double slope = (out(inverter("0.5501")) - out(inverter("0.5499"))) / 0.0002;
  const std::size_t k = c.number("out");
  CHECK(slope < -2 && near(c.at(1e3, "vin")[k].real(), slope, 1e-3));
  CHECK(std::abs(c.at(1e12, "vin")[k]) < 0.7);  // too fast for it
}

// A supply with VDD and VSS, half of each resistor and coil on both sides, and the same with all of it on one side.
static void both_sides() {
  const Circuit two = read_netlist("both sides\nvreg p0 0 1.2\nr1 p0 p1 2.5m\nl1 p1 p2 2.5n\nr2 0 n1 2.5m\nl2 n1 n2 2.5n\nc1 p2 m 10u\nrc1 m n2 2m\n"
                                   "l3 p2 p3 0.25n\nr3 p3 vdd 7.5m\nl4 n2 n3 0.25n\nr4 n3 vss 7.5m\nc2 vdd d 1n\nrc2 d vss 20m\niblock vdd vss 0\n");
  const Circuit one = read_netlist("one side\nvreg p0 0 1.2\nr1 p0 p1 5m\nl1 p1 p2 5n\nc1 p2 m 10u\nrc1 m 0 2m\nl3 p2 p3 0.5n\nr3 p3 vdd 15m\nc2 vdd d 1n\nrc2 d 0 20m\niblock vdd 0 0\n");
  const AcAnalysis a(two), b(one);
  for (double f = 1e4; f < 1e10; f *= 1.7) {
    const auto v = a.at(f, "iblock");
    const Complex between = v[a.number("vdd")] - v[a.number("vss")], simple = b.at(f, "iblock")[b.number("vdd")];
    CHECK(std::abs(between - simple) < 1e-6 * std::abs(simple));
    CHECK(near(std::abs(v[a.number("vss")]), std::abs(simple) / 2, 1e-6));  // VSS moves by half of it
  }
}

int main() {
  grid();
  waves();
  both_sides();
  std::puts("emir: ok");
}
