#pragma once
// Reads a SPICE netlist: the text that describes a circuit.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/netlist-parsing
#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

struct Line {
  std::size_t number;  // in the file, for messages
  std::string text;    // without comments, in lower case, with its continuation lines
};

[[noreturn]] inline void fail(const Line& line, const std::string& what) { throw std::runtime_error("line " + std::to_string(line.number) + ": " + what); }

struct Lines {
  std::string title;
  std::vector<Line> lines;
};

inline Lines split_lines(std::string_view file) {
  Lines out;
  std::size_t number = 0;
  bool script = false;  // between .control and .endc: commands for ngspice, not a circuit
  while (!file.empty()) {
    std::string_view raw = file.substr(0, file.find('\n'));
    file.remove_prefix(std::min(raw.size() + 1, file.size()));
    if (++number == 1) {  // always the title, whatever it looks like
      out.title = raw.substr(0, raw.find('\r'));
      continue;
    }
    raw = raw.substr(0, raw.find_first_of(";$\r"));  // a comment at the end
    raw.remove_prefix(std::min(raw.find_first_not_of(" \t"), raw.size()));
    if (raw.empty() || raw[0] == '*') continue;

    std::string text(raw);
    for (char& c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (text.starts_with(".control")) script = true;
    if (!script && text[0] == '+') {
      if (out.lines.empty()) fail({number, ""}, "nothing to continue");
      out.lines.back().text += ' ' + text.substr(1);
    } else if (!script) {
      if (text == ".end" || text.starts_with(".end ")) break;
      out.lines.push_back({number, std::move(text)});
    }
    if (text.starts_with(".endc")) script = false;
  }
  return out;
}

// "pulse(0 1.8 1n)" and "w = 2u" become separate words; '=' stays a word of its own.
inline std::vector<std::string> words(std::string_view text) {
  std::vector<std::string> out;
  bool open = false;  // is the last word still growing?
  for (const char c : text) {
    if (c == '=') {
      out.emplace_back("=");
      open = false;
    } else if (c == ' ' || c == '\t' || c == '(' || c == ')' || c == ',') {
      open = false;
    } else {
      if (!open) out.emplace_back();
      out.back() += c;
      open = true;
    }
  }
  return out;
}

// "4.7k" is 4700, "10uF" is 0.00001. Letters after the unit prefix mean nothing.
inline bool read_number(std::string_view word, double& value) {
  if (word.starts_with('+')) word.remove_prefix(1);
  const auto [end, error] = std::from_chars(word.data(), word.data() + word.size(), value);
  if (error != std::errc{}) return false;
  std::string_view rest(end, static_cast<std::size_t>(word.data() + word.size() - end));
  for (const char c : rest)
    if (!std::isalpha(static_cast<unsigned char>(c))) return false;
  if (rest.empty()) return true;
  if (rest.starts_with("meg")) return value *= 1e6, true;  // before 'm'!
  if (rest.starts_with("mil")) return value *= 25.4e-6, true;
  switch (rest[0]) {
    case 't': value *= 1e12; break;
    case 'g': value *= 1e9; break;
    case 'k': value *= 1e3; break;
    case 'm': value *= 1e-3; break;
    case 'u': value *= 1e-6; break;
    case 'n': value *= 1e-9; break;
    case 'p': value *= 1e-12; break;
    case 'f': value *= 1e-15; break;
    default: break;  // "5v", "100ohm"
  }
  return true;
}

inline double number(const Line& line, const std::string& word) {
  double value = 0;
  if (!read_number(word, value)) fail(line, "not a number: '" + word + "'");
  return value;
}

using Parameters = std::map<std::string, double>;

struct Source {
  std::string shape = "dc";     // dc, pulse, sin or pwl
  std::vector<double> numbers;  // what the shape needs, in the order of SPICE
};

struct Element {
  char kind = 0;                   // r c l v i d m
  std::string name;                // "r1", or "x3.r1" from inside a subcircuit
  std::vector<std::size_t> nodes;  // places in Circuit::nodes; 0 is ground
  double value = 0;                // of r, c and l
  Source source;                   // of v and i
  std::string model;               // of d and m
  Parameters parameters;           // such as w and l
  std::size_t line = 0;
};

struct Model {
  std::string type;  // "nmos", "d", ...
  Parameters parameters;
};

struct Circuit {
  std::string title;
  std::vector<std::string> nodes{"0"};
  std::vector<Element> elements;
  std::map<std::string, Model> models;
  std::vector<Line> commands;  // ".tran 1n 1u" and the like, for the simulator

  std::size_t node(const std::string& name) {
    if (name == "0" || name == "gnd") return 0;
    const auto [place, fresh] = places_.try_emplace(name, nodes.size());
    if (fresh) nodes.push_back(name);
    return place->second;
  }

 private:
  std::unordered_map<std::string, std::size_t> places_;
};

struct Subcircuit {
  std::vector<std::string> ports;
  std::vector<Line> lines;
};

class Parser {
 public:
  explicit Parser(std::string_view file) {
    Lines input = split_lines(file);
    circuit_.title = std::move(input.title);
    std::vector<Line> top;
    Subcircuit* inside = nullptr;
    std::size_t opened = 0;
    for (Line& line : input.lines) {
      const std::vector<std::string> w = words(line.text);
      if (w.empty()) continue;
      if (w[0] == ".subckt") {
        if (inside) fail(line, ".subckt inside another one, which began in line " + std::to_string(opened));
        if (w.size() < 3) fail(line, ".subckt needs a name and at least one port");
        const auto [place, fresh] = subcircuits_.try_emplace(w[1]);
        if (!fresh) fail(line, "a second subcircuit named '" + w[1] + "'");
        inside = &place->second;
        inside->ports.assign(w.begin() + 2, w.end());
        opened = line.number;
      } else if (w[0] == ".ends") {
        if (!inside) fail(line, ".ends without .subckt");
        inside = nullptr;
      } else if (w[0] == ".model") {
        read_model(line, w);
      } else {
        (inside ? inside->lines : top).push_back(std::move(line));
      }
    }
    if (inside) throw std::runtime_error("line " + std::to_string(opened) + ": .subckt without .ends");
    place(top, "", {}, 0);
    for (const Element& e : circuit_.elements)
      if (!e.model.empty() && !circuit_.models.contains(e.model)) fail({e.line, ""}, "no model named '" + e.model + "'");
  }

  Circuit circuit() && { return std::move(circuit_); }

 private:
  using Names = std::map<std::string, std::string>;  // port -> node outside

  void read_model(const Line& line, const std::vector<std::string>& w) {
    if (w.size() < 3) fail(line, ".model needs a name and a type");
    circuit_.models[w[1]] = {w[2], parameters(line, w, 3)};
  }

  static Parameters parameters(const Line& line, const std::vector<std::string>& w, std::size_t i) {
    Parameters out;
    for (; i < w.size(); i += 3) {
      if (i + 2 >= w.size() || w[i + 1] != "=") fail(line, "expected name=value at '" + w[i] + "'");
      out[w[i]] = number(line, w[i + 2]);
    }
    return out;
  }

  // Places all lines into the circuit. Inside a subcircuit, `prefix` is "x3." and `ports` says what is connected.
  void place(const std::vector<Line>& lines, const std::string& prefix, const Names& ports, int depth) {
    if (depth > 100) fail(lines.at(0), "a subcircuit contains itself");
    for (const Line& line : lines) {
      const std::vector<std::string> w = words(line.text);
      const auto need = [&](std::size_t n, const char* form) {
        if (w.size() < n) fail(line, "'" + w[0] + "' is incomplete, expected: " + form);
      };
      const auto node = [&](std::size_t i) {
        if (w[i] == "0" || w[i] == "gnd") return std::size_t{0};
        const auto port = ports.find(w[i]);
        return circuit_.node(port != ports.end() ? port->second : prefix + w[i]);
      };

      Element e;
      e.kind = w[0][0];
      e.name = prefix + w[0];
      e.line = line.number;
      switch (e.kind) {
        case '.':
          if (!prefix.empty()) fail(line, "'" + w[0] + "' doesn't belong into a subcircuit");
          circuit_.commands.push_back(line);
          continue;
        case 'r': case 'c': case 'l':
          need(4, "name node node value");
          e.nodes = {node(1), node(2)};
          e.value = number(line, w[3]);
          if (e.value <= 0) fail(line, "'" + w[0] + "' needs a value above 0");
          break;
        case 'v': case 'i':
          need(4, "name node node value");
          e.nodes = {node(1), node(2)};
          e.source = read_source(line, w);
          break;
        case 'd':
          need(4, "name anode cathode model");
          e.nodes = {node(1), node(2)};
          e.model = w[3];
          e.parameters = parameters(line, w, 4);
          break;
        case 'm':
          need(6, "name drain gate source body model");
          e.nodes = {node(1), node(2), node(3), node(4)};
          e.model = w[5];
          e.parameters = parameters(line, w, 6);
          break;
        case 'x': {
          need(3, "name nodes... subcircuit");
          const auto found = subcircuits_.find(w.back());
          if (found == subcircuits_.end()) fail(line, "no subcircuit named '" + w.back() + "'");
          const Subcircuit& s = found->second;
          if (w.size() - 2 != s.ports.size())
            fail(line, "'" + w.back() + "' has " + std::to_string(s.ports.size()) + " ports, not " + std::to_string(w.size() - 2));
          Names connected;
          for (std::size_t i = 0; i < s.ports.size(); ++i) connected[s.ports[i]] = circuit_.nodes[node(i + 1)];
          place(s.lines, e.name + ".", connected, depth + 1);
          continue;
        }
        default: fail(line, "unknown element '" + w[0] + "'");
      }
      if (!names_.try_emplace(e.name, line.number).second) fail(line, "'" + w[0] + "' is already in line " + std::to_string(names_[e.name]));
      circuit_.elements.push_back(std::move(e));
    }
  }

  static Source read_source(const Line& line, const std::vector<std::string>& w) {
    Source s;
    std::size_t i = 3;
    if (w[i] == "dc" || w[i] == "pulse" || w[i] == "sin" || w[i] == "pwl") s.shape = w[i++];
    for (; i < w.size(); ++i) s.numbers.push_back(number(line, w[i]));
    const std::size_t n = s.numbers.size();
    if ((s.shape == "dc" && n != 1) || (s.shape == "pulse" && (n < 2 || n > 7)) || (s.shape == "sin" && (n < 3 || n > 5)) || (s.shape == "pwl" && (n < 2 || n % 2)))
      fail(line, "wrong number of values for " + s.shape);
    if (s.shape == "pwl")
      for (std::size_t k = 2; k < n; k += 2)
        if (s.numbers[k] <= s.numbers[k - 2]) fail(line, "the times of pwl must grow");
    return s;
  }

  Circuit circuit_;
  std::unordered_map<std::string, Subcircuit> subcircuits_;
  std::unordered_map<std::string, std::size_t> names_;
};

inline Circuit read_netlist(std::string_view file) { return Parser(file).circuit(); }

// Things that are allowed in the text, but can't be simulated.
inline std::vector<std::string> problems(const Circuit& c) {
  std::vector<std::string> out;
  std::vector<int> ends(c.nodes.size());
  std::vector<std::size_t> group(c.nodes.size());  // nodes that are connected for direct current
  for (std::size_t i = 0; i < group.size(); ++i) group[i] = i;
  const auto root = [&](std::size_t i) {
    while (group[i] != i) i = group[i] = group[group[i]];
    return i;
  };
  for (const Element& e : c.elements) {
    for (const std::size_t n : e.nodes) ++ends[n];
    if (e.kind == 'c' || e.kind == 'i') continue;  // no path for direct current
    if (e.kind == 'm') group[root(e.nodes[0])] = root(e.nodes[2]);  // from drain to source; the gate is isolated
    else group[root(e.nodes[0])] = root(e.nodes[1]);
  }
  if (ends[0] == 0) out.push_back("nothing is connected to ground (node 0)");
  for (std::size_t i = 1; i < c.nodes.size(); ++i) {
    if (ends[i] == 1) out.push_back("node '" + c.nodes[i] + "' has only one connection");
    else if (root(i) != root(0)) out.push_back("node '" + c.nodes[i] + "' has no path to ground for direct current");
  }
  return out;
}
