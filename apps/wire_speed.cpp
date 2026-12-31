//   build/wire_speed [--waves file.txt]
// Long wires: how the time grows with the length, what repeaters bring, and what the neighbours do.
#include <cstdio>
#include <fstream>
#include <string>

#include "circuit/parasitics.hpp"
#include "circuit/timing.hpp"

static std::string inverter(const std::string& name, const std::string& in, const std::string& out, double size) {
  return "mp" + name + " " + out + " " + in + " vdd vdd p w=" + std::to_string(2 * size) + "u l=90n\nmn" + name + " " + out + " " + in + " 0 0 n w=" + std::to_string(size) + "u l=90n\n";
}
static const std::string head = "wires\n" + transistor_models + "vdd vdd 0 1.2\n";

static Transient simulate(const std::string& netlist, double stop) {
  TransientOptions o;
  o.stop = stop, o.max_step = stop / 200;
  return transient(read_netlist(netlist), o);
}

int main(int argc, char** argv) {
  const WireShape shape;
  const WireCapacitance c = wire_capacitance(shape, 2);
  const double ohm = ohm_per_um(shape);
  std::printf("%.3f ohm per um, %.4f fF per um to the ground, %.4f to each neighbour, %.4f together\n", ohm, c.ground, c.neighbour, c.total(2));

  std::puts("\nan ideal step at the beginning of a wire of 1 mm, until its end reaches half:");
  const double rc = ohm * 1000 * c.total(2) * 1000 * 1e-3;  // ps
  for (const int pieces : {1, 2, 5, 10, 20, 40}) {
    const std::string s = head + "v0 w0 0 pwl(0 0 1p 1.2)\n" + wire_netlist("w", 1000, ohm, c.total(2), {}, pieces);
    const auto t = crossings(simulate(s, 1e-9), "w" + std::to_string(pieces));
    std::printf("  %2d pieces: %6.1f ps = %.3f RC\n", pieces, t.at(0).time * 1e12 - 0.5, (t.at(0).time * 1e12 - 0.5) / rc);
  }

  std::puts("\nan inverter of 6 um + 12 um drives the wire, another one is at the end:");
  for (const double mm : {0.1, 0.25, 0.5, 1.0, 2.0, 4.0})
    for (const int parts : {1, 2, 4, 8}) {
      if (parts > 1 && mm != 4.0) continue;
      std::string s = head + "vin in 0 pwl(0 0 100p 0 140p 1.2)\n" + inverter("d", "in", "a0", 6);
      for (int k = 0; k < parts; ++k) {
        const std::string wire(1, static_cast<char>('a' + k)), next(1, static_cast<char>('b' + k));
        s += wire_netlist(wire, mm * 1000 / parts, ohm, c.total(2), {}, 12) + inverter("e" + wire, wire + "12", k + 1 < parts ? next + "0" : "out", 6);
      }
      s += "cl out 0 20f\n";
      const auto t = crossings(simulate(s, 100e-12 + 200e-12 + mm * mm * 600e-12), "out");
      std::printf("  %.2f mm, %2d inverters in between: %6.0f ps\n", mm, parts - 1, (t.at(0).time - 120e-12) * 1e12);
    }

  std::puts("\nthree wires of 0.5 mm side by side, driven by inverters of 3 um + 6 um. The middle one rises, its neighbours");
  const auto three = [&](const std::string& middle, const std::string& sides) {
    std::string s = head + "vm m 0 " + middle + "\nvs s 0 " + sides + "\n" + inverter("1", "s", "a0", 3) + inverter("2", "m", "b0", 3) + inverter("3", "s", "c0", 3);
    s += wire_netlist("a", 500, ohm, c.ground + c.neighbour, {}, 12) + wire_netlist("c", 500, ohm, c.ground + c.neighbour, {}, 12);
    s += wire_netlist("b", 500, ohm, c.ground, {{"a", c.neighbour}, {"c", c.neighbour}}, 12);
    return simulate(s + inverter("4", "b12", "out", 3) + "cl out 0 20f\n", 1.5e-9);
  };
  const std::string falls = "pwl(0 1.2 500p 1.2 540p 0)", rises = "pwl(0 0 500p 0 540p 1.2)";
  for (const auto& [what, sides] : {std::pair<const char*, std::string>{"rise, too", falls}, {"stay quiet", "1.2"}, {"fall", rises}}) {
    const auto t = crossings(three(falls, sides), "b12");
    std::printf("  %-10s: %5.1f ps\n", what, (t.back().time - 520e-12) * 1e12);
  }
  if (argc > 2 && std::string(argv[1]) == "--waves") {  // time in ps, voltage at the end of a neighbour and of the middle wire
    std::ofstream out(argv[2]);
    int number = 0;
    for (const auto& [middle, sides] : {std::pair<std::string, std::string>{falls, falls}, {falls, "1.2"}, {falls, rises}, {"1.2", falls}}) {
      const Transient r = three(middle, sides);
      const auto k = [&](const char* n) { return static_cast<std::size_t>(std::find(r.names.begin(), r.names.end(), n) - r.names.begin()); };
      for (std::size_t i = 0; i < r.times.size(); ++i) out << number << ' ' << (r.times[i] - 520e-12) * 1e12 << ' ' << r.values[i][k("v(a12)")] << ' ' << r.values[i][k("v(b12)")] << '\n';
      ++number;
    }
  }
  for (const auto& [middle, sides, from] : {std::tuple<const char*, std::string, double>{"1.2", falls, 0.0}, {"0", rises, 1.2}}) {
    const Transient r = three(middle, sides);
    const auto k = static_cast<std::size_t>(std::find(r.names.begin(), r.names.end(), "v(b12)") - r.names.begin());
    double most = 0;
    for (const auto& v : r.values) most = std::max(most, std::abs(v[k] - from));
    std::printf("  a middle wire that should stay at %.1f V moves by %.2f V when its neighbours switch\n", from, most);
  }
}
