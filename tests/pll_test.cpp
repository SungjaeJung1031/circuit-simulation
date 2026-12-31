#include <cmath>
#include <cstdio>
#include <vector>

#include "check.hpp"
#include "circuit/pll.hpp"

const double pi = 3.14159265358979323846;

void locks() {
  for (const int n : {12, 16, 20}) {
    Pll pll({}, n, 0.3);
    std::vector<PllPoint> out;
    pll.run(40e-6, out);
    CHECK(std::abs(out.back().frequency - n * 10e6) < 1);  // to 1 Hz in 160 MHz
    CHECK(std::abs(out.back().early) < 1e-12);
  }
}

// Near the lock, the loop must swing like the textbook says: s^2 + 2 z w s + w^2.
void like_the_theory() {
  PllDesign d;
  d.r = 2.5e3;  // little damping, so that it swings
  d.c2 = 1e-15;
  Pll pll(d, 16, 0.6);
  std::vector<PllPoint> out;
  pll.run(10e-6, out);
  out.clear();
  pll.set_divider(17);
  pll.run(30e-6, out);
  const double w = std::sqrt(d.pump * d.gain / (17 * d.c1)), z = d.r * d.c1 * w / 2, swing = w * std::sqrt(1 - z * z);
  std::vector<double> tops;  // the largest and smallest frequencies, one after the other
  std::vector<double> when;
  for (std::size_t i = 1; i + 1 < out.size() && tops.size() < 6; ++i) {
    const double a = out[i - 1].frequency, b = out[i].frequency, c = out[i + 1].frequency;
    if ((b - a) * (c - b) < 0 && std::abs(b - 170e6) > 1e3) tops.push_back(std::abs(b - 170e6)), when.push_back(out[i].time);
  }
  CHECK(tops.size() >= 5);
  CHECK(std::abs((when[4] - when[0]) / 4 / (pi / swing) - 1) < 0.05);
  CHECK(std::abs(std::log(tops[0] / tops[4]) / 4 / (pi * z / std::sqrt(1 - z * z)) - 1) < 0.1);
}

// Too fast for its reference: with 40 times the current, it can't stay in lock.
void too_fast() {
  PllDesign d;
  d.pump = 2e-3;
  Pll pll(d, 16, 0.6);
  std::vector<PllPoint> out;
  pll.run(5e-6, out);
  pll.set_divider(17);
  pll.run(60e-6, out);
  double worst = 0;
  for (const PllPoint& p : out)
    if (p.time > 50e-6) worst = std::max(worst, std::abs(p.frequency - 170e6));
  CHECK(worst > 1e6);
}

int main() {
  locks();
  like_the_theory();
  too_fast();
  std::puts("pll: OK");
}
