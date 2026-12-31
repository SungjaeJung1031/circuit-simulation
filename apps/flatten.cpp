// Reads a netlist, prints what is in it, and writes it again without subcircuits.
//   build/flatten circuit.cir [flat.cir]
#include <cstdio>
#include <exception>
#include <fstream>
#include <iterator>

#include "circuit/netlist.hpp"

std::string text(double v) {
  char buffer[32];
  return {buffer, std::to_chars(buffer, buffer + sizeof buffer, v).ptr};
}

int main(int argc, char** argv) try {
  if (argc < 2) return std::puts("usage: flatten circuit.cir [flat.cir]"), 1;
  std::ifstream in(argv[1], std::ios::binary);
  if (!in) throw std::runtime_error(std::string("can't open ") + argv[1]);
  const std::string file{std::istreambuf_iterator<char>(in), {}};
  const Circuit c = read_netlist(file);

  std::map<char, int> count;
  for (const Element& e : c.elements) ++count[e.kind];
  std::printf("%s\n%zu nodes besides ground, %zu elements:", c.title.c_str(), c.nodes.size() - 1, c.elements.size());
  for (const auto& [kind, n] : count) std::printf(" %d %c", n, kind);
  std::puts("");
  for (const std::string& p : problems(c)) std::printf("warning: %s\n", p.c_str());
  if (argc < 3) return 0;

  std::ofstream out(argv[2]);
  out << c.title << '\n';
  for (const auto& [name, m] : c.models) {
    out << ".model " << name << ' ' << m.type << " (";
    for (const auto& [k, v] : m.parameters) out << k << '=' << text(v) << ' ';
    out << ")\n";
  }
  for (const Element& e : c.elements) {
    out << e.kind << '_' << e.name;  // the first letter says what it is
    for (const std::size_t n : e.nodes) out << ' ' << c.nodes[n];
    if (e.kind == 'v' || e.kind == 'i') {
      out << ' ' << e.source.shape;
      if (e.source.shape != "dc") out << '(';
      for (const double v : e.source.numbers) out << ' ' << text(v);
      if (e.source.shape != "dc") out << ')';
    } else if (e.model.empty()) {
      out << ' ' << text(e.value);
    } else {
      out << ' ' << e.model;
      for (const auto& [k, v] : e.parameters) out << ' ' << k << '=' << text(v);
    }
    out << '\n';
  }
  for (const Line& l : c.commands) out << l.text << '\n';
  out << ".end\n";
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
