#pragma once
// A small transistor model with the most important effects of short transistors, and with the charges.
// In a netlist, it's called level=100, a number that SPICE doesn't use.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/transistor-models
#include <array>
#include <cmath>
#include <cstddef>

// A number that carries its slopes against three voltages. Every calculation keeps them up to date.
struct Dual {
  double value = 0;
  std::array<double, 3> slope{};

  Dual() = default;
  Dual(double v) : value(v) {}  // a constant: all slopes are 0
  static Dual variable(double v, std::size_t which) {
    Dual x(v);
    x.slope[which] = 1;
    return x;
  }
};
// The result f(a), where `df` is the derivative of f at this point
inline Dual chain(const Dual& a, double f, double df) {
  Dual r(f);
  for (std::size_t i = 0; i < 3; ++i) r.slope[i] = df * a.slope[i];
  return r;
}
inline Dual operator+(const Dual& a, const Dual& b) {
  Dual r(a.value + b.value);
  for (std::size_t i = 0; i < 3; ++i) r.slope[i] = a.slope[i] + b.slope[i];
  return r;
}
inline Dual operator-(const Dual& a, const Dual& b) {
  Dual r(a.value - b.value);
  for (std::size_t i = 0; i < 3; ++i) r.slope[i] = a.slope[i] - b.slope[i];
  return r;
}
inline Dual operator*(const Dual& a, const Dual& b) {
  Dual r(a.value * b.value);
  for (std::size_t i = 0; i < 3; ++i) r.slope[i] = a.slope[i] * b.value + a.value * b.slope[i];
  return r;
}
inline Dual operator/(const Dual& a, const Dual& b) {
  Dual r(a.value / b.value);
  for (std::size_t i = 0; i < 3; ++i) r.slope[i] = (a.slope[i] - r.value * b.slope[i]) / b.value;
  return r;
}
inline Dual sqrt(const Dual& a) {
  const double s = std::sqrt(a.value);
  return chain(a, s, 0.5 / s);
}
inline Dual log(const Dual& a) { return chain(a, std::log(a.value), 1 / a.value); }
inline Dual power(const Dual& a, double e) { return chain(a, std::pow(a.value, e), e * std::pow(a.value, e - 1)); }
// 0 for very negative numbers, x for large ones, and smooth between them: ln(1 + e^x)
inline Dual soft(const Dual& x) {
  if (x.value > 40) return x;
  const double e = std::exp(x.value);
  return chain(x, std::log1p(e), e / (1 + e));
}

struct CompactModel {
  double w, l;
  double vto;          // the threshold: the gate voltage at which the channel fills
  double kp;           // how well the channel conducts
  double n;            // below the threshold: how much gate voltage is lost on the way
  double vc;           // the speed limit: the voltage along the channel at which it's felt
  double sigma;        // how much the drain lowers the threshold
  double theta;        // how much a strong gate slows the electrons down
  double lambda;       // how much the current still rises in saturation
  double gamma, phi;   // how the body shifts the threshold
  double cox;          // capacitance of the gate, per area
  double cov;          // capacitance between gate and source or drain where they overlap, per width
  double cj;           // capacitance between drain or source and the body below them, per width
};

struct CompactResult {
  Dual current;                              // from drain to source
  Dual gate, drain, source, body;            // the charges at the four ends; together they are 0
};

// All voltages are measured from the source, and vds >= 0. The slopes are those against vgs, vds and vbs.
inline CompactResult compact(double vgs_now, double vds_now, double vbs_now, const CompactModel& m) {
  constexpr double ut = 1.380649e-23 * 300.15 / 1.602176634e-19;  // the thermal voltage, 0.0259 V
  const Dual vgs = Dual::variable(vgs_now, 0), vds = Dual::variable(vds_now, 1), vbs = Dual::variable(vbs_now, 2);

  const Dual depth = sqrt(0.01 * soft((m.phi - vbs) / 0.01));  // like sqrt(phi - vbs), but never of a negative number
  const Dual vt = m.vto - m.sigma * vds + m.gamma * (depth - std::sqrt(m.phi));
  const double width = 2 * m.n * ut;
  const Dual over = width * soft((vgs - vt) / width);  // how full the channel is at the source, in volts

  const Dual vsat = 2 / m.n * over / (1 + sqrt(1 + 2 / (m.n * m.vc) * over)) + 4 * ut;
  const Dual x = vds / vsat, x2 = x * x;
  const Dual veff = vds / power(1 + x2 * x2, 0.25);  // vds, but not more than vsat
  const Dual far = width * soft((vgs - vt - m.n * veff) / width);  // how full it is at the drain

  CompactResult r;
  r.current = m.kp * m.w / m.l / (2 * m.n) * (over * over - far * far) * (1 + m.lambda * log(1 + (vds - veff) / vsat)) / ((1 + 1 / m.vc * veff) * (1 + m.theta * over));

  // The charge in the channel, and how it's shared between drain and source (Ward and Dutton)
  const double area = m.w * m.l * m.cox;
  const Dual a = over + 1e-12, b = far + 1e-12, sum = a + b;
  const Dual channel = area * 2 / 3 * (a * a + a * b + b * b) / sum;
  const Dual at_drain = area * 2 / 15 * (2 * a * a * a + 4 * a * a * b + 6 * a * b * b + 3 * b * b * b) / (sum * sum);
  const Dual overlap_source = m.w * m.cov * vgs, overlap_drain = m.w * m.cov * (vgs - vds);
  r.gate = channel + overlap_source + overlap_drain;
  const Dual below_source = 0 - m.w * m.cj * vbs, below_drain = m.w * m.cj * (vds - vbs);
  r.drain = below_drain - at_drain - overlap_drain;
  r.source = below_source + at_drain - channel - overlap_source;
  r.body = 0 - below_drain - below_source;
  return r;
}
