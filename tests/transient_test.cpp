#include <cmath>
#include <cstdio>
#include <string>

#include "check.hpp"
#include "circuit/transient.hpp"

double at(const Transient& r, const std::string& name, double t) {  // straight line between two steps
  std::size_t k = 0, i = 1;
  while (r.names[k] != name) ++k;
  while (i + 1 < r.times.size() && r.times[i] < t) ++i;
  const double part = (t - r.times[i - 1]) / (r.times[i] - r.times[i - 1]);
  return r.values[i - 1][k] + part * (r.values[i][k] - r.values[i - 1][k]);
}

// 1 V through 1k into 1u, from a sine: the exact solution is known. Halving the step must show the order.
void order() {
  const Circuit c = read_netlist("t\nv1 in 0 sin(0 1 100)\nr1 in out 1k\nc1 out 0 1u\n");
  const double w = 2 * 3.14159265358979 * 100, tau = 1e-3, t = 10e-3;
  const double exact = (std::sin(w * t) - w * tau * std::cos(w * t) + w * tau * std::exp(-t / tau)) / (1 + w * w * tau * tau);
  for (const auto& [method, factor] : {std::pair{Method::backward_euler, 2.0}, {Method::trapezoidal, 4.0}, {Method::gear2, 4.0}}) {
    double error[2];
    for (int k = 0; k < 2; ++k) {
      TransientOptions o;
      o.stop = t;
      o.fixed_step = 1e-4 / (1 << k) / 4;
      o.method = method;
      error[k] = std::abs(transient(c, o).values.back()[2] - exact);
    }
    CHECK(std::abs(error[0] / error[1] - factor) < 0.1 * factor);
  }
}

// A coil and a capacitor swing forever. Only the trapezoidal rule keeps the height.
void swing() {
  const Circuit c = read_netlist("t\ni1 0 a pulse(1m 0 0 1n 1n 1)\nl1 a 0 1m\nc1 a 0 1u\nr1 a 0 1g\n");
  const auto height = [&](Method m) {
    TransientOptions o;
    o.stop = 4e-3;
    o.fixed_step = 2e-6;
    o.method = m;
    const Transient r = transient(c, o);
    double top = 0;
    for (std::size_t i = r.times.size() * 9 / 10; i < r.times.size(); ++i) top = std::max(top, std::abs(r.values[i][1]));
    return top / (1e-3 * std::sqrt(1e-3 / 1e-6));
  };
  CHECK(std::abs(height(Method::trapezoidal) - 1) < 0.01);
  CHECK(height(Method::backward_euler) < 0.2);
}

void automatic() {
  // A step at 1 ms that takes 1 ns. The solver has to find it, and to stay exact.
  const Circuit c = read_netlist("t\nv1 in 0 pulse(0 1 1m 1n 1n 1)\nr1 in out 1k\nc1 out 0 1u\n");
  for (const Method m : {Method::backward_euler, Method::trapezoidal, Method::gear2}) {
    TransientOptions o;
    o.stop = 10e-3;
    o.tolerance = 1e-5;
    o.method = m;
    const Transient r = transient(c, o);
    double worst = 0;
    for (std::size_t i = 0; i < r.times.size(); ++i) worst = std::max(worst, std::abs(r.values[i][2] - (r.times[i] <= 1e-3 ? 0 : 1 - std::exp(-(r.times[i] - 1e-3 - 0.5e-9) / 1e-3))));
    CHECK(worst < 3e-3);
    CHECK(r.times.back() == 10e-3 && std::find(r.times.begin(), r.times.end(), 1e-3) != r.times.end());
  }
}

void sources() {
  const Source pulse{"pulse", {1, 3, 1, 1, 2, 4, 10}};
  CHECK(at_time(pulse, 0.5, 1) == 1 && at_time(pulse, 1.5, 1) == 2 && at_time(pulse, 5, 1) == 3 && at_time(pulse, 7, 1) == 2 && at_time(pulse, 9, 1) == 1 && at_time(pulse, 11.5, 1) == 2);
  const Source pwl{"pwl", {0, 0, 1, 2, 3, 0}};
  CHECK(at_time(pwl, 0.5, 1) == 1 && at_time(pwl, 1, 1) == 2 && at_time(pwl, 2, 1) == 1 && at_time(pwl, 9, 1) == 0);
}

int main() {
  sources();
  order();
  swing();
  automatic();
  std::puts("transient: OK");
}
