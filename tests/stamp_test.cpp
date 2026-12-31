#include <cmath>
#include <cstdio>
#include <map>
#include <random>

#include "check.hpp"
#include "circuit/stamp.hpp"

std::map<std::string, double> op(const std::string& body) {
  const Solution s = operating_point(read_netlist("t\n" + body));
  std::map<std::string, double> out;
  for (std::size_t i = 1; i < s.names.size(); ++i) out[s.names[i]] = s.values[i];
  return out;
}
bool near(double a, double b) { return std::abs(a - b) < 1e-9; }
bool about(double a, double b) { return std::abs(a - b) < 1e-7; }  // gmin moves the voltages by about 1e-8

std::string error_of(const std::string& body) {
  try {
    op(body);
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

void one_stamp() {
  System s(3);
  stamp_conductance(s, 1, 3, 0.5);
  CHECK(s.at(1, 1) == 0.5 && s.at(3, 3) == 0.5 && s.at(1, 3) == -0.5 && s.at(3, 1) == -0.5 && s.at(2, 2) == 0);
}

void small_circuits() {
  auto x = op("v1 in 0 5\nr1 in out 1k\nr2 out 0 4k");
  CHECK(near(x["v(in)"], 5) && near(x["v(out)"], 4) && near(x["i(v1)"], -1e-3));  // the source delivers: negative, as in SPICE
  x = op("i1 0 a 2m\nr1 a 0 1k");
  CHECK(near(x["v(a)"], 2));
  x = op("v1 a 0 3\nv2 b a 2\nr1 b 0 1k");  // sources on top of each other
  CHECK(near(x["v(b)"], 5) && near(x["i(v2)"], -5e-3));
  x = op("v1 a 0 sin(1 5 1k)\nr1 a b 1k\nl1 b c 1m\nr2 c 0 1k\nc1 c 0 1u\nc2 b a 1n");  // at rest: l is a wire, c a gap
  CHECK(near(x["v(c)"], 0.5) && near(x["v(b)"], 0.5) && near(x["i(l1)"], 0.5e-3));
}

void impossible() {
  CHECK(error_of("v1 a 0 1\nv2 a 0 2\nr1 a 0 1") == "no unique solution: nothing determines i(v2)");
  CHECK(error_of("v1 a 0 1\nr1 a 0 1\nc1 a b 1n\nc2 b 0 1n") == "no unique solution: nothing determines v(b)");
  CHECK(error_of("v1 a 0 1\nd1 a 0 x\n.model x nmos") == "line 3: 'd1' can't use a model of type 'nmos'");
  CHECK(error_of("v1 a 0 1\nm1 a a 0 0 x\n.model x nmos (level=54)") == "model 'x': only level 1 and level 100 are known");
  CHECK(error_of("v1 a 0 1\nd1 a 0 x\n.model x d (rs=1)") == "model 'x': 'rs' isn't supported");
  CHECK(error_of("v1 in 0 5\nr1 in out 1.5k\nr2 out 0 2k\nc1 out nowhere 1m") == "no unique solution: nothing determines v(nowhere)");
}

const std::string amplifier = "vin in 0 2\nvdd vdd 0 5\nrd vdd out 5k\nm1 out in 0 0 nch w=10u l=1u\n.model nch nmos (vto=1 kp=100u lambda=0.02)";

void curved() {
  // Saturated: 0.5 mA * (1 + 0.02 v) through 5k, so 1.05 v = 2.5
  auto x = op(amplifier);
  CHECK(about(x["v(out)"], 2.5 / 1.05) && near(x["i(vdd)"], -(5 - 2.5 / 1.05) / 5000));
  CHECK(operating_point(read_netlist("t\n" + amplifier)).rounds == 3);
  // The same circuit upside down, with a PMOS
  x = op("vin in 0 3\nvdd vdd 0 5\nrd out 0 5k\nm1 out in vdd vdd pch w=10u l=1u\n.model pch pmos (vto=-1 kp=100u lambda=0.02)");
  CHECK(about(x["v(out)"], 5 - 2.5 / 1.05));
  // Drain and source are equal: exchanging them changes nothing
  x = op("vin in 0 2\nvdd vdd 0 5\nrd vdd out 5k\nm1 0 in out 0 nch w=10u l=1u\n.model nch nmos (vto=1 kp=100u lambda=0.02)");
  CHECK(about(x["v(out)"], 2.5 / 1.05));
  x = op("v1 in 0 5\nr1 in out 1k\nd1 out 0 dio\n.model dio d (is=1e-14)");
  CHECK(std::abs((5 - x["v(out)"]) / 1000 - 1e-14 * std::expm1(x["v(out)"] / 0.0258649)) < 1e-6);
}

// The slopes must fit the current: compared with tiny steps in every direction.
void slopes() {
  std::mt19937 random(5);
  std::uniform_real_distribution<double> to(0, 3);
  const MosfetModel m{1e-3, 0.5, 0.05, 0.4, 0.8};
  const double h = 1e-6;
  for (int i = 0; i < 1000; ++i) {
    const double g = to(random), d = to(random) + 0.01, b = -to(random);
    const Mosfet t = mosfet(g, d, b, m);
    const auto slope = [&](double dg, double dd, double db) { return (mosfet(g + dg, d + dd, b + db, m).current - mosfet(g - dg, d - dd, b - db, m).current) / (2 * h); };
    CHECK(std::abs(slope(h, 0, 0) - t.gm) < 1e-8 && std::abs(slope(0, h, 0) - t.gds) < 1e-8 && std::abs(slope(0, 0, h) - t.gmb) < 1e-8);
  }
}

// In every solution, the currents at each node add up to zero.
void kirchhoff() {
  std::mt19937 random(3);
  for (int round = 0; round < 200; ++round) {
    const std::size_t nodes = 2 + random() % 12;
    int k = 0;
    std::string body = "v1 n1 0 " + std::to_string(1 + random() % 9) + "\n";
    for (std::size_t i = 2; i <= nodes; ++i) body += "r" + std::to_string(++k) + " n" + std::to_string(i) + " n" + std::to_string(1 + random() % (i - 1)) + " " + std::to_string(1 + random() % 9999) + "\n";
    for (std::size_t i = 0; i < nodes; ++i) body += "r" + std::to_string(++k) + " n" + std::to_string(1 + random() % nodes) + " " + (random() % 3 ? "n" + std::to_string(1 + random() % nodes) : "0") + " " + std::to_string(1 + random() % 9999) + "\n";
    body += "i1 0 n" + std::to_string(nodes) + " 1m\n";
    const Circuit c = read_netlist("t\n" + body);
    const Solution s = operating_point(c);
    std::vector<double> sum(c.nodes.size());
    for (const Element& e : c.elements) {
      const double i = e.kind == 'r' ? (s.values[e.nodes[0]] - s.values[e.nodes[1]]) / e.value : e.kind == 'i' ? 1e-3 : s.values[c.nodes.size()];
      sum[e.nodes[0]] += i;
      sum[e.nodes[1]] -= i;
    }
    for (const double current : sum) CHECK(std::abs(current) < 1e-10);
  }
}

// 1 V through 1k into 1u, discharged at first: v = 1 - exp(-t / 1 ms). Halving the step must halve the error.
void time_steps() {
  double error[2];
  for (int k = 0; k < 2; ++k) {
    const int steps = 1000 << k;
    double v = 0;
    for (int i = 0; i < steps; ++i) {
      System s(3);
      stamp_voltage(s, 1, 0, 3, 1);
      stamp_conductance(s, 1, 2, 1e-3);
      stamp_capacitor(s, 2, 0, 1e-6, 1e-3 / steps, v);
      std::size_t failed = 0;
      v = solve(s, failed)[2];
    }
    error[k] = std::abs(v - (1 - std::exp(-1.0)));
  }
  CHECK(error[0] < 1e-3 && std::abs(error[0] / error[1] - 2) < 0.01);

  // 1 V through 1 ohm into 1 mH: the current is 1 - exp(-t / 1 ms) A
  double current = 0;
  for (int i = 0; i < 1000; ++i) {
    System s(4);
    stamp_voltage(s, 1, 0, 3, 1);
    stamp_conductance(s, 1, 2, 1);
    stamp_inductor(s, 2, 0, 4, 1e-3, 1e-6, current);
    std::size_t failed = 0;
    current = solve(s, failed)[4];
  }
  CHECK(std::abs(current - (1 - std::exp(-1.0))) < 1e-3);
}

int main() {
  one_stamp();
  small_circuits();
  impossible();
  kirchhoff();
  curved();
  slopes();
  time_steps();
  std::puts("stamp: OK");
}
