// The supply seen from the chip: its impedance over the frequency, and what that means in time.
//   build/pdn_impedance [--table]
#include <cstdio>
#include <string>

#include "circuit/ac.hpp"
#include "circuit/transient.hpp"

// Board, package and chip, the same as in pll_noise.cpp. The block takes 50 mA in pulses.
static std::string pdn(const std::string& decoupling, const std::string& extra, double period, const std::string& resistance = "20m") {
  char block[200];
  std::snprintf(block, sizeof block, "iblock vdd 0 pulse(0 50m 1n 0.1n 0.1n %gn %gn)\n", period / 2 - 0.1, period);
  return "a pdn\nvreg reg 0 1.2\nrboard reg b1 5m\nlboard b1 board 5n\ncboard board b2 10u\nrcb b2 0 2m\n"
         "lpackage board p1 0.5n\nrpackage p1 pads 5m\nrgrid pads vdd 10m\ncdecap vdd d1 " + decoupling + "\nrdecap d1 0 " + resistance + "\n" + extra + block;
}

static double swing(const std::string& netlist) {  // in volts, after it has settled
  TransientOptions o;
  o.stop = 1e-6, o.max_step = 0.1e-9;
  const Transient r = transient(read_netlist(netlist), o);
  const auto k = static_cast<std::size_t>(std::find(r.names.begin(), r.names.end(), "v(vdd)") - r.names.begin());
  double low = 1e9, high = -1e9;
  for (std::size_t i = 0; i < r.times.size(); ++i)
    if (r.times[i] > 0.9e-6) low = std::min(low, r.values[i][k]), high = std::max(high, r.values[i][k]);
  return high - low;
}

int main(int argc, char** argv) {
  const std::vector<std::pair<const char*, std::string>> chips{{"100 pF", "100p"}, {"1 nF", "1n"}, {"10 nF", "10n"}};
  if (argc > 1 && std::string(argv[1]) == "--table") {
    std::puts("frequency_hz 100pF 1nF 10nF");
    for (int k = 0; k <= 700; ++k) {
      const double f = std::pow(10, 3 + k / 100.0);
      std::printf("%.6g", f);
      for (const auto& [name, value] : chips) {
        const Circuit c = read_netlist(pdn(value, "", 5));
        const AcAnalysis a(c);
        std::printf(" %.6g", std::abs(a.at(f, "iblock")[a.number("vdd")]));
      }
      std::puts("");
    }
    return 0;
  }
  for (const auto& [name, value] : chips) {
    const Circuit c = read_netlist(pdn(value, "", 5));
    const AcAnalysis a(c);
    double most = 0, where = 0;
    for (double f = 1e6; f < 1e10; f *= 1.002)
      if (const double z = std::abs(a.at(f, "iblock")[a.number("vdd")]); z > most) most = z, where = f;
    std::printf("%-6s  highest impedance %.2f ohm at %.0f MHz, %.3f ohm at 200 MHz\n", name, most, where * 1e-6, std::abs(a.at(200e6, "iblock")[a.number("vdd")]));
  }

  std::puts("\n1 nF on the chip. The block switches with different frequencies:");
  const Circuit c = read_netlist(pdn("1n", "", 5));
  const AcAnalysis a(c);
  for (const double mhz : {25.0, 50.0, 75.0, 100.0, 150.0, 200.0, 225.0, 250.0, 300.0, 400.0, 800.0}) {
    const double z = std::abs(a.at(mhz * 1e6, "iblock")[a.number("vdd")]);
    // The basic wave of a square from 0 to 50 mA goes up and down by 2 / pi times 50 mA.
    std::printf("  %4.0f MHz: impedance %5.3f ohm, basic wave alone %5.1f mV, simulated swing %5.1f mV\n", mhz, z, z * 50 * 4 / 3.14159265, swing(pdn("1n", "", 1000 / mhz)) * 1e3);
  }

  std::puts("\n1 nF, 225 MHz, with more resistance in series to the capacitor:");
  for (const char* ohm : {"20m", "100m", "300m", "700m", "1.5"}) {
    const Circuit d = read_netlist(pdn("1n", "", 5, ohm));
    const AcAnalysis b(d);
    double most = 0;
    for (double f = 1e6; f < 1e9; f *= 1.005) most = std::max(most, std::abs(b.at(f, "iblock")[b.number("vdd")]));
    std::printf("  %4s ohm: highest impedance %.2f ohm, at 225 MHz the supply swings by %5.1f mV\n", ohm, most, swing(pdn("1n", "", 1000 / 225.0, ohm)) * 1e3);
  }
}
