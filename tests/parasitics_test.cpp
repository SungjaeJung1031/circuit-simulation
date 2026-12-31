#include <cmath>
#include <fstream>
#include <sstream>

#include "check.hpp"
#include "circuit/layout.hpp"
#include "circuit/parasitics.hpp"
#include "circuit/timing.hpp"

static bool near(double a, double b, double part) { return std::abs(a - b) <= part * std::abs(b); }

static std::string text_of(const char* file) {
  std::ifstream in(std::string(LAYOUT) + "/" + file);
  CHECK(in);
  std::stringstream s;
  s << in.rdbuf();
  return s.str();
}
static std::vector<Device> devices(const std::string& text) {
  std::istringstream in(text);
  return Extractor(read_layout(in)).run().devices;
}
static Device device(bool p, double w, const char* gate, const char* a, const char* b) {
  Device d;
  d.p = p, d.w = w, d.l = 0.09, d.gate = gate, d.a = a, d.b = b;
  return d;
}

static void cells() {
  const std::string inv = text_of("inv.layout"), nand = text_of("nand.layout");
  const auto found = devices(inv);
  CHECK(same_circuit(found, {device(true, 0.6, "a", "y", "vdd"), device(false, 0.3, "a", "0", "y")}));
  CHECK(!same_circuit(found, {device(true, 0.5, "a", "y", "vdd"), device(false, 0.3, "a", "0", "y")}));
  CHECK(!same_circuit(found, {device(true, 0.6, "y", "a", "vdd"), device(false, 0.3, "a", "0", "y")}));
  CHECK(near(found[0].area[0], 0.24 * 0.3, 1e-9) && near(found[0].edge[0], 1.08, 1e-9));
  const std::vector<Device> circuit{device(true, 0.6, "a", "y", "vdd"), device(true, 0.6, "b", "vdd", "y"), device(false, 0.6, "a", "0", "between"), device(false, 0.6, "b", "between", "y")};
  CHECK(same_circuit(devices(nand), circuit));
  std::vector<Device> parallel = circuit;
  parallel[2].b = "y", parallel[3].a = "0";
  CHECK(!same_circuit(devices(nand), parallel));

  // Without its contact, the output is no longer connected to the p transistor.
  std::string cut = inv;
  cut.replace(cut.find("contact  550 1740  670 1860"), 27, "");
  CHECK(!same_circuit(devices(cut), {device(true, 0.6, "a", "y", "vdd"), device(false, 0.3, "a", "0", "y")}));
  bool refused = false;
  try {
    devices(inv + "metal1 600 1800 700 2500\n");  // from the output to the supply
  } catch (const std::runtime_error&) {
    refused = true;
  }
  CHECK(refused);
}

static void field() {
  // A square inside of a square of twice the size. The exact result is known: 10.2341 times epsilon. A quarter is enough.
  Field f(1, 1, 0.01);
  const int inner = f.conductor(0, 0, 0.5, 0.5);
  f.conductor(1, 0, 1, 1);
  f.conductor(0, 1, 0.99, 1);
  const auto q = f.charges(inner);
  CHECK(near(4 * q[0] / epsilon_oxide, 10.2341, 0.002));
  CHECK(std::abs(q[0] + q[1] + q[2]) < 1e-5);  // all of the field ends somewhere
  // One wire above a plane, compared with the formula of Sakurai and Tamaru.
  for (const double w : {0.5, 1.0, 3.0}) {
    Field one(w + 20, 12, 0.1);
    one.conductor(0, 0, w + 20, 0);
    const int wire = one.conductor(10, 1, 10 + w, 2);
    CHECK(near(one.charges(wire)[1] / epsilon_oxide, 1.15 * w + 2.80, 0.06));
  }
  WireShape close, far;
  far.space = 0.42;
  const WireCapacitance a = wire_capacitance(close, 2, 0.02), b = wire_capacitance(far, 2, 0.02);
  CHECK(a.neighbour > 3 * b.neighbour && a.ground < b.ground && a.total(2) > b.total(2));
}

static void wires() {
  // Two straight wires side by side, 10 squares long, and one far away.
  Routing r{Grid{20, 20, 2}, {}, {}, {}, 0};
  for (const int y : {5, 6, 15}) {
    r.pins.push_back({r.grid.index(3, y, 0), r.grid.index(13, y, 0)});
    r.pieces.emplace_back();
    for (int x = 3; x < 13; ++x) r.pieces.back().push_back({r.grid.index(x, y, 0), r.grid.index(x + 1, y, 0)});
  }
  const WireShape shape;
  const auto nets = extract_wires(r, shape, 0.28);
  const WireCapacitance alone = wire_capacitance(shape, 0), one = wire_capacitance(shape, 1);
  CHECK(near(nets[0].ground, 2.8 * one.ground, 1e-6) && near(nets[0].coupling.at(1), 2.8 * one.neighbour, 1e-6));
  CHECK(near(nets[1].coupling.at(0), nets[0].coupling.at(1), 1e-6));
  CHECK(nets[2].coupling.empty() && near(nets[2].total(), 2.8 * alone.ground, 1e-6));
  CHECK(near(nets[2].elmore, 0.5 * 2.8 * ohm_per_um(shape) * nets[2].total() * 1e-3, 1e-6));  // half of R times C

  // The simulated delay of a long wire is 0.38 RC. Elmore's 0.5 RC has to be above it.
  const double ohm = 700, farad = 200;  // of 1 mm, in fF
  const std::string s = "a wire\nv0 w0 0 pwl(0 0 1p 1.2)\n" + wire_netlist("w", 1000, ohm / 1000, farad / 1000, {}, 20);
  TransientOptions o;
  o.stop = 1e-9;
  const auto t = crossings(transient(read_netlist(s), o), "w20");
  CHECK(t.size() == 1 && near(t[0].time - 0.5e-12, 0.379 * ohm * farad * 1e-15, 0.01));
}

int main() {
  cells();
  field();
  wires();
  std::puts("parasitics: ok");
}
