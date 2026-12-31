// Calculates how the voltages move in time, and prints them as a table.
//   build/tran [--method be|trap|gear] [--tolerance volts] [--step seconds] [--stats] circuit.cir
// The end comes from the line ".tran step stop" in the netlist. With --step, all steps have this length.
#include <cstdio>
#include <exception>
#include <fstream>
#include <iterator>
#include <string>

#include "circuit/transient.hpp"

int main(int argc, char** argv) try {
  TransientOptions o;
  bool stats = false;
  std::string file;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    const auto value = [&] { return i + 1 < argc ? std::string(argv[++i]) : throw std::runtime_error(a + " needs a value"); };
    if (a == "--stats") stats = true;
    else if (a == "--tolerance") o.tolerance = std::stod(value());
    else if (a == "--step") o.fixed_step = std::stod(value());
    else if (a == "--method") {
      const std::string m = value();
      o.method = m == "be" ? Method::backward_euler : m == "gear" ? Method::gear2 : m == "trap" ? Method::trapezoidal : throw std::runtime_error("unknown method: " + m);
    } else file = a;
  }
  if (file.empty()) return std::puts("usage: tran [--method be|trap|gear] [--tolerance volts] [--step seconds] [--stats] circuit.cir"), 1;
  std::ifstream in(file, std::ios::binary);
  if (!in) throw std::runtime_error("can't open " + file);
  const std::string text{std::istreambuf_iterator<char>(in), {}};
  const Circuit c = read_netlist(text);
  for (const Line& line : c.commands) {
    const std::vector<std::string> w = words(line.text);
    if (w[0] == ".tran" && (w.size() < 3 || !read_number(w[2], o.stop))) fail(line, "expected: .tran step stop");
  }
  if (o.stop <= 0) throw std::runtime_error("the netlist needs a line .tran step stop");
  const Transient r = transient(c, o);
  if (stats) {
    std::printf("%zu steps, %ld repeated for accuracy, %ld because they didn't settle\n", r.times.size() - 1, r.too_inaccurate, r.not_settled);
    std::printf("%ld rounds, stamping %.4f s, solving %.4f s, %zu unknowns\n", r.rounds, r.stamping, r.solving, r.names.size() - 1);
    return 0;
  }
  std::printf("time");
  for (std::size_t k = 1; k < r.names.size(); ++k) std::printf(" %s", r.names[k].c_str());
  std::puts("");
  for (std::size_t i = 0; i < r.times.size(); ++i) {
    std::printf("%.12g", r.times[i]);
    for (std::size_t k = 1; k < r.names.size(); ++k) std::printf(" %.9g", r.values[i][k]);
    std::puts("");
  }
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
