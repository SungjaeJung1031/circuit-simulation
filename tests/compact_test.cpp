#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

#include "check.hpp"
#include "circuit/transient.hpp"

const CompactModel model{1e-6, 90e-9, 0.3697, 0.0005881, 1.087, 0.9117, 0.04859, 1.539, 0.7423, 0.0525, 0.8, 0.0115, 1.144e-9, 0.9e-9};

// The slopes that Dual carries along must be those that tiny steps show.
void slopes() {
  std::mt19937 random(1);
  std::uniform_real_distribution<double> to(0, 1.2);
  const double h = 1e-6;
  for (int i = 0; i < 2000; ++i) {
    const double v[3] = {to(random), to(random) + 1e-3, -to(random)};
    const CompactResult r = compact(v[0], v[1], v[2], model);
    for (std::size_t k = 0; k < 3; ++k) {
      double up[3] = {v[0], v[1], v[2]}, down[3] = {v[0], v[1], v[2]};
      up[k] += h, down[k] -= h;
      const CompactResult a = compact(up[0], up[1], up[2], model), b = compact(down[0], down[1], down[2], model);
      const auto fits = [&](const Dual& x, const Dual& p, const Dual& q, double size) { return std::abs((p.value - q.value) / (2 * h) - x.slope[k]) < 1e-6 * size; };
      CHECK(fits(r.current, a.current, b.current, 1e-3));
      CHECK(fits(r.gate, a.gate, b.gate, 1e-15) && fits(r.drain, a.drain, b.drain, 1e-15) && fits(r.source, a.source, b.source, 1e-15));
    }
    CHECK(std::abs(r.gate.value + r.drain.value + r.source.value + r.body.value) < 1e-28);  // no charge appears from nowhere
  }
}

void currents() {
  const auto i = [](double g, double d) { return compact(g, d, 0, model).current.value; };
  CHECK(i(0, 1.2) > 1e-10 && i(0, 1.2) < 1e-9);  // off, but not quite
  CHECK(std::abs(std::log10(i(0.1, 1.2) / i(0, 1.2)) * 0.0598 * 1.087 / 0.1 - 1) < 0.02);  // 10 times more current for each 65 mV
  CHECK(i(1.2, 1.2) > 7e-4 && i(1.2, 1.2) < 8.5e-4 && i(1.2, 0) == 0);
}

// An inverter that has only its own charges must still need time, and a capacitor between gate and output pushes it above the supply.
void switching() {
  const Circuit c = read_netlist(
      "t\n.model n nmos (level=100 vto=0.3697 kp=0.0005881 n=1.087 vc=0.9117 sigma=0.04859 theta=1.539 lambda=0.7423 gamma=0.0525 phi=0.8 tox=3n cov=1.144n cj=0.9n)\n"
      ".model p pmos (level=100 vto=-0.378 kp=0.0002443 n=1.1 vc=2.032 sigma=0.04556 theta=1.018 lambda=0.806 gamma=0.05228 phi=0.8 tox=3n cov=1.144n cj=0.9n)\n"
      "vdd vdd 0 1.2\nvin in 0 pulse(0 1.2 50p 10p 10p 1n)\nmp out in vdd vdd p w=2u l=90n\nmn out in 0 0 n w=1u l=90n\n");
  TransientOptions o;
  o.stop = 200e-12;
  const Transient r = transient(c, o);
  double top = 0;
  for (const auto& x : r.values) top = std::max(top, x[3]);
  CHECK(top > 1.22 && top < 1.6 && std::abs(r.values.back()[3]) < 1e-3);
}

int main() {
  slopes();
  currents();
  switching();
  std::puts("compact: OK");
}
