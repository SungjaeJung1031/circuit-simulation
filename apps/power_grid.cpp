// The supply of a chip of 1 mm x 1 mm that takes 1 A. Pads around the border, or spread over the chip.
//   build/power_grid [--netlist file.cir]   writes a small one as resistors, with our drops as comments
#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>

#include "circuit/power_grid.hpp"

constexpr double limit = 10;  // mA per um^2, 1 MA per cm^2

static PowerGrid chip(std::size_t n, bool spread) {
  PowerGrid g(n, 1000.0 / static_cast<double>(n - 1), 2, 0.9);
  // Half of the current is taken evenly, the other half by a block of a tenth of the area.
  std::vector<std::size_t> block;
  for (std::size_t y = 0; y < n; ++y)
    for (std::size_t x = 0; x < n; ++x) {
      g.load[g.at(x, y)] = 0.5 / static_cast<double>(n * n);
      const double u = static_cast<double>(x) / static_cast<double>(n - 1), v = static_cast<double>(y) / static_cast<double>(n - 1);
      if (u >= 0.55 && u <= 0.87 && v >= 0.35 && v <= 0.67) block.push_back(g.at(x, y));
    }
  for (const std::size_t k : block) g.load[k] += 0.5 / static_cast<double>(block.size());
  const std::size_t part = (n - 1) / 40;
  if (spread) {
    for (std::size_t y = 4; y <= 36; y += 8)
      for (std::size_t x = 4; x <= 36; x += 8) g.pad[g.at(x * part, y * part)] = 1;
  } else {
    for (std::size_t k = 0; k < 24; ++k) {
      const std::size_t side = k / 6, along = (3 + 6 * (k % 6)) * part + part * (k % 6 > 2), end = n - 1;
      g.pad[side == 0 ? g.at(along, 0) : side == 1 ? g.at(end, along) : side == 2 ? g.at(end - along, end) : g.at(0, end - along)] = 1;
    }
  }
  return g;
}

static void show(const std::string& name, PowerGrid& g) {
  g.solve();
  std::size_t too_much = 0;
  for (const Segment& w : g.wires) too_much += g.density(w) > limit;
  std::printf("%-34s worst drop %5.1f mV (%.1f%%), worst density %5.1f mA/um^2, %3zu of %zu wires above the limit\n", name.c_str(), g.worst_drop() * 1e3, g.worst_drop() / 1.2 * 100, g.worst_density(), too_much, g.wires.size());
}

int main(int argc, char** argv) {
  if (argc > 2 && std::string(argv[1]) == "--netlist") {
    PowerGrid g = chip(41, true);
    g.solve(1e-12);
    std::ofstream out(argv[2]);
    out << "a power grid\n";
    for (std::size_t k = 0; k < g.wires.size(); ++k) out << 'r' << k << " n" << g.wires[k].a << " n" << g.wires[k].b << ' ' << 1 / g.conductance(g.wires[k]) << '\n';
    for (std::size_t k = 0; k < g.load.size(); ++k) {
      out << 'i' << k << " n" << k << " 0 " << g.load[k] << "\n* drop " << k << ' ' << g.drop[k] << '\n';
      if (g.pad[k]) out << 'v' << k << " n" << k << " 0 1.2\n";
    }
    return 0;
  }
  PowerGrid border = chip(41, false), spread = chip(41, true);
  show("24 pads around the border", border);
  show("25 pads spread over the chip", spread);

  std::puts("\nmake every wire above the limit wider, and calculate again:");
  const double metal = border.metal();
  for (int round = 1; border.worst_density() > limit && round < 50; ++round) {
    for (Segment& w : border.wires) if (border.density(w) > limit) w.width *= 1.05 * border.density(w) / limit;  // a bit more, since wide wires attract current
    show("  round " + std::to_string(round), border);
  }
  std::printf("  %.1f%% more metal\n", 100 * (border.metal() / metal - 1));

  PowerGrid wide = chip(41, false);
  for (Segment& w : wide.wires) w.width *= border.metal() / metal;
  show("the same metal for all wires", wide);

  std::puts("\nlifetime with Black's equation, compared with the limit at 105 degrees:");
  for (const auto& [density, celsius] : {std::pair{1.0, 105.0}, {2.0, 105.0}, {0.5, 105.0}, {1.0, 115.0}, {1.0, 125.0}, {1.0, 85.0}})
    std::printf("  %.1f times the current density, %3.0f degrees: %6.2f\n", density, celsius, lifetime(density, celsius));

  std::puts("\nhow the solver grows:");
  for (const std::size_t n : {41u, 81u, 161u, 321u}) {
    PowerGrid g = chip(n, false);
    const auto t0 = std::chrono::steady_clock::now();
    g.solve();
    std::printf("  %7zu crossings: %5d rounds, %.4f s\n", n * n, g.rounds, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  }
}
