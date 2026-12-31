#include <cmath>
#include <cstdio>

#include "check.hpp"
#include "circuit/netlist.hpp"

double value(std::string_view word) {
  double v = 0;
  return read_number(word, v) ? v : NAN;
}
bool same(double a, double b) { return std::abs(a - b) <= 1e-12 * std::abs(b); }

std::string error_of(const std::string& body) {
  try {
    read_netlist("title\n" + body);
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

void numbers() {
  CHECK(same(value("4.7k"), 4700) && same(value("10uf"), 1e-5) && same(value("1meg"), 1e6) && same(value("1m"), 1e-3));
  CHECK(same(value("100ohm"), 100) && same(value("5v"), 5) && same(value("1e-9"), 1e-9) && same(value("-2.5m"), -2.5e-3));
  CHECK(same(value("+3"), 3) && same(value("2e3k"), 2e6) && same(value("1mil"), 25.4e-6) && same(value("3f"), 3e-15));
  CHECK(std::isnan(value("abc")) && std::isnan(value("")) && std::isnan(value("1k5")) && std::isnan(value("1.2.3")));
}

void simple() {
  const Circuit c = read_netlist("r1 looks like a part, but is the title\r\n* a filter\r\nV1 IN 0 SIN(0 1\n* between\n+ 1k)\nR1 in Out 4.7K ; good\nC1 out gnd 10nF\n.tran 1u 5m\n.end\nR9 x y z\n");
  CHECK(c.elements.size() == 3 && c.nodes.size() == 3 && c.nodes[1] == "in" && c.nodes[2] == "out");
  CHECK(c.elements[0].source.shape == "sin" && c.elements[0].source.numbers == std::vector<double>({0, 1, 1000}));
  CHECK(c.elements[1].nodes == std::vector<std::size_t>({1, 2}) && same(c.elements[1].value, 4700) && c.elements[1].line == 6);
  CHECK(c.elements[2].nodes[1] == 0 && same(c.elements[2].value, 1e-8));
  CHECK(c.commands.size() == 1 && problems(c).empty());
}

void subcircuits() {
  const Circuit c = read_netlist(
      "t\n.subckt half a b\nr1 a m 1k\nr2 m b 1k\n.ends\n.subckt both p q\nx1 p s half\nx2 s q half\n.ends\nv1 in 0 1\nx7 in 0 both\n.model n nmos (vto = 0.45 kp=300u)\nm1 in in 0 0 n w=2u l=0.18u\n");
  CHECK(c.elements.size() == 6);
  CHECK(c.elements[1].name == "x7.x1.r1" && c.nodes[c.elements[1].nodes[0]] == "in" && c.nodes[c.elements[1].nodes[1]] == "x7.x1.m");
  CHECK(c.nodes[c.elements[3].nodes[0]] == "x7.s" && c.elements[4].nodes[1] == 0);
  CHECK(c.models.at("n").type == "nmos" && same(c.models.at("n").parameters.at("kp"), 3e-4) && same(c.elements[5].parameters.at("w"), 2e-6));
}

void mistakes() {
  CHECK(error_of("r1 a b") == "line 2: 'r1' is incomplete, expected: name node node value");
  CHECK(error_of("r1 a b 1k5") == "line 2: not a number: '1k5'");
  CHECK(error_of("r1 a b 0") == "line 2: 'r1' needs a value above 0");
  CHECK(error_of("r1 a b 1\n\nR1 b 0 1") == "line 4: 'r1' is already in line 2");
  CHECK(error_of("q1 a b c") == "line 2: unknown element 'q1'");
  CHECK(error_of("+ 1k") == "line 2: nothing to continue");
  CHECK(error_of("d1 a 0 dx") == "line 2: no model named 'dx'");
  CHECK(error_of("x1 a b nope") == "line 2: no subcircuit named 'nope'");
  CHECK(error_of(".subckt s a b\nr1 a b 1\n.ends\nx1 a s") == "line 5: 's' has 2 ports, not 1");
  CHECK(error_of(".subckt s a b\nr1 a b 1") == "line 2: .subckt without .ends");
  CHECK(error_of(".subckt s a b\nx1 a b s\n.ends\nx1 a b s") == "line 3: a subcircuit contains itself");
  CHECK(error_of("v1 a 0 pwl(0 0 1n 1 1n 0)") == "line 2: the times of pwl must grow");
  CHECK(error_of("m1 a b c d n w 2") == "line 2: expected name=value at 'w'");
}

void warnings() {
  const auto all = [](const std::string& body) {
    std::string s;
    for (const std::string& p : problems(read_netlist("t\n" + body))) s += p + "|";
    return s;
  };
  CHECK(all("v1 a 0 1\nr1 a b 1") == "node 'b' has only one connection|");
  CHECK(all("v1 a 0 1\nc1 a b 1\nc2 b 0 1") == "node 'b' has no path to ground for direct current|");
  CHECK(all("v1 a b 1\nr1 a b 1") == "nothing is connected to ground (node 0)|node 'a' has no path to ground for direct current|node 'b' has no path to ground for direct current|");
}

int main() {
  numbers();
  simple();
  subcircuits();
  mistakes();
  warnings();
  std::puts("netlist: OK");
}
