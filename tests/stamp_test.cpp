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
  CHECK(error_of("v1 a 0 1\nd1 a 0 x\n.model x d") == "line 3: 'd1' isn't linear, and can't be stamped yet");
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

int main() {
  one_stamp();
  small_circuits();
  impossible();
  kirchhoff();
  std::puts("stamp: OK");
}
