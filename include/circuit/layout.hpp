#pragma once
// Reads a layout, rectangles on layers, and finds the transistors and the connections in it.
// Post: https://sungjaejung1031.github.io/blog/scientific-computing/parasitics
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <istream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

enum Layer { nwell, diff, poly, contact, metal1, via1, metal2, layer_count };
inline constexpr std::array<const char*, layer_count> layer_names{"nwell", "diff", "poly", "contact", "metal1", "via1", "metal2"};

struct Rectangle {
  Layer layer;
  int left, bottom, right, top;  // nm
};
struct Label {
  Layer layer;
  int x, y;
  std::string name;
};
struct Layout {
  std::vector<Rectangle> shapes;
  std::vector<Label> labels;
};

inline Layer layer_named(const std::string& name) {
  for (std::size_t l = 0; l < layer_count; ++l)
    if (name == layer_names[l]) return static_cast<Layer>(l);
  throw std::runtime_error("unknown layer: " + name);
}

inline Layout read_layout(std::istream& in) {
  Layout out;
  for (std::string line; std::getline(in, line);) {
    std::istringstream text(line.substr(0, line.find('#')));
    std::string word;
    if (!(text >> word)) continue;
    if (word == "label") {
      Label l{};
      std::string layer;
      if (!(text >> layer >> l.x >> l.y >> l.name)) throw std::runtime_error("can't read: " + line);
      l.layer = layer_named(layer);
      out.labels.push_back(l);
    } else {
      Rectangle r{layer_named(word), 0, 0, 0, 0};
      if (!(text >> r.left >> r.bottom >> r.right >> r.top) || r.left >= r.right || r.bottom >= r.top) throw std::runtime_error("can't read: " + line);
      out.shapes.push_back(r);
    }
  }
  return out;
}

struct Device {
  bool p = false;
  double w = 0, l = 0;                   // um
  std::string gate, a, b;                // a and b are source and drain. A layout doesn't say which is which.
  std::array<double, 2> area{}, edge{};  // of a and b, in um^2 and um
};

struct Metal {
  double area = 0, edge = 0;  // um^2, um
};
struct Extracted {
  std::vector<Device> devices;
  std::map<std::string, Metal> metal;  // the lowest metal of each net
};

class Extractor {
 public:
  explicit Extractor(const Layout& layout) {
    // Cut the plane at every edge of every shape. Inside each tile, nothing changes any more.
    std::set<int> xs, ys;
    for (const Rectangle& r : layout.shapes) xs.insert({r.left, r.right}), ys.insert({r.bottom, r.top});
    if (xs.empty()) throw std::runtime_error("an empty layout");
    x_.assign(xs.begin(), xs.end()), y_.assign(ys.begin(), ys.end());
    nx_ = x_.size() - 1, ny_ = y_.size() - 1;
    for (auto& l : on_) l.assign(nx_ * ny_, 0);
    for (const Rectangle& r : layout.shapes)
      for (std::size_t j = place(y_, r.bottom); y_[j] < r.top; ++j)
        for (std::size_t i = place(x_, r.left); x_[i] < r.right; ++i) on_[r.layer][j * nx_ + i] = 1;

    // Where poly crosses diff, there's a channel. It cuts the diff into source and drain.
    channel_.assign(nx_ * ny_, 0);
    for (std::size_t t = 0; t < nx_ * ny_; ++t)
      if (on_[poly][t] && on_[diff][t]) channel_[t] = 1, on_[diff][t] = 0;

    group_.resize((layer_count + 1) * nx_ * ny_);
    for (std::size_t g = 0; g < group_.size(); ++g) group_[g] = g;
    for (const Layer l : {diff, poly, metal1, metal2}) join_neighbours(on_[l], l);
    join_neighbours(channel_, layer_count);
    for (std::size_t t = 0; t < nx_ * ny_; ++t) {
      if (on_[contact][t] && on_[metal1][t]) {
        if (on_[poly][t]) join(id(poly, t), id(metal1, t));
        else if (on_[diff][t]) join(id(diff, t), id(metal1, t));
      }
      if (on_[via1][t] && on_[metal1][t] && on_[metal2][t]) join(id(metal1, t), id(metal2, t));
    }
    for (const Label& l : layout.labels) {
      const std::size_t t = tile_at(l.x, l.y);
      if (!on_[l.layer][t]) throw std::runtime_error("the label " + l.name + " is on nothing");
      const auto [found, fresh] = names_.try_emplace(root(id(l.layer, t)), l.name);
      if (!fresh && found->second != l.name) throw std::runtime_error("short circuit between " + found->second + " and " + l.name);
    }
  }

  Extracted run() {
    Extracted out;
    std::map<std::size_t, std::vector<std::size_t>> channels;  // the tiles of each
    for (std::size_t t = 0; t < nx_ * ny_; ++t)
      if (channel_[t]) channels[root(id(layer_count, t))].push_back(t);
    std::map<std::size_t, int> gates_beside;  // each piece of diff can belong to two transistors
    std::vector<std::vector<std::size_t>> sides;
    for (const auto& [c, tiles] : channels) {
      Device d;
      double area = 0;
      std::map<std::size_t, std::pair<double, std::size_t>> touching;  // piece of diff -> how long, and one tile of it
      for (const std::size_t t : tiles) {
        area += width(t) * height(t);
        d.p = on_[nwell][t];
        d.gate = name(id(poly, t));
        for_edges(t, [&](std::size_t beside, double length) {
          if (beside != none && on_[diff][beside]) {
            auto& [sum, tile] = touching[piece(beside)];
            sum += length, tile = beside;
          }
        });
      }
      if (touching.size() != 2) throw std::runtime_error("a gate needs a source and a drain, but there are " + std::to_string(touching.size()) + " pieces of diff");
      const auto &a = *touching.begin(), &b = *std::next(touching.begin());
      d.w = (a.second.first + b.second.first) / 2;
      d.l = area / d.w;
      d.a = name(id(diff, a.second.second)), d.b = name(id(diff, b.second.second));
      ++gates_beside[a.first], ++gates_beside[b.first];
      sides.push_back({a.first, b.first});
      out.devices.push_back(d);
    }
    std::map<std::size_t, Metal> pieces;
    for (std::size_t t = 0; t < nx_ * ny_; ++t) {
      const auto measure = [&](Layer l, Metal& m) {
        m.area += width(t) * height(t);
        for_edges(t, [&](std::size_t beside, double length) { m.edge += beside == none || !on_[l][beside] ? length : 0; });
      };
      if (on_[diff][t]) measure(diff, pieces[piece(t)]);
      if (on_[metal1][t]) measure(metal1, out.metal[name(id(metal1, t))]);
    }
    for (std::size_t k = 0; k < out.devices.size(); ++k)
      for (const std::size_t s : {0u, 1u}) {
        const std::size_t p = sides[k][s];
        out.devices[k].area[s] = pieces[p].area / gates_beside[p];
        out.devices[k].edge[s] = pieces[p].edge / gates_beside[p];
      }
    return out;
  }

 private:
  static constexpr std::size_t none = static_cast<std::size_t>(-1);

  static std::size_t place(const std::vector<int>& all, int v) { return static_cast<std::size_t>(std::lower_bound(all.begin(), all.end(), v) - all.begin()); }
  std::size_t tile_at(int x, int y) const {
    if (x < x_.front() || x >= x_.back() || y < y_.front() || y >= y_.back()) throw std::runtime_error("a label is outside of the layout");
    const auto i = static_cast<std::size_t>(std::upper_bound(x_.begin(), x_.end(), x) - x_.begin()) - 1;
    const auto j = static_cast<std::size_t>(std::upper_bound(y_.begin(), y_.end(), y) - y_.begin()) - 1;
    return j * nx_ + i;
  }
  double width(std::size_t t) const { return (x_[t % nx_ + 1] - x_[t % nx_]) * 1e-3; }
  double height(std::size_t t) const { return (y_[t / nx_ + 1] - y_[t / nx_]) * 1e-3; }
  std::size_t id(int layer, std::size_t t) const { return static_cast<std::size_t>(layer) * nx_ * ny_ + t; }

  template <class F>
  void for_edges(std::size_t t, F f) const {  // f(tile beside it, or none; length of the edge)
    const std::size_t i = t % nx_, j = t / nx_;
    f(i > 0 ? t - 1 : none, height(t)), f(i + 1 < nx_ ? t + 1 : none, height(t));
    f(j > 0 ? t - nx_ : none, width(t)), f(j + 1 < ny_ ? t + nx_ : none, width(t));
  }

  std::size_t root(std::size_t g) {
    while (group_[g] != g) g = group_[g] = group_[group_[g]];
    return g;
  }
  void join(std::size_t a, std::size_t b) { group_[root(a)] = root(b); }
  void join_neighbours(const std::vector<char>& on, int layer) {
    for (std::size_t t = 0; t < nx_ * ny_; ++t) {
      if (!on[t]) continue;
      if (t % nx_ + 1 < nx_ && on[t + 1]) join(id(layer, t), id(layer, t + 1));
      if (t + nx_ < nx_ * ny_ && on[t + nx_]) join(id(layer, t), id(layer, t + nx_));
    }
    if (layer == diff) {  // remember the pieces before contacts join them with the same net somewhere else
      piece_.assign(nx_ * ny_, none);
      for (std::size_t t = 0; t < nx_ * ny_; ++t)
        if (on[t]) piece_[t] = root(id(diff, t));
    }
  }
  std::size_t piece(std::size_t t) const { return piece_[t]; }

  std::string name(std::size_t g) {
    const auto [found, fresh] = names_.try_emplace(root(g), "");
    if (fresh) found->second = "n" + std::to_string(++unnamed_);
    return found->second;
  }

  std::vector<int> x_, y_;
  std::size_t nx_ = 0, ny_ = 0;
  std::array<std::vector<char>, layer_count> on_;
  std::vector<char> channel_;
  std::vector<std::size_t> group_, piece_;
  std::map<std::size_t, std::string> names_;
  int unnamed_ = 0;
};

// Layout versus schematic: are these the same transistors, with the same connections? Finds a mapping of the unnamed nodes.
inline bool same_circuit(std::vector<Device> a, const std::vector<Device>& b, std::map<std::string, std::string> names = {}) {
  if (a.empty() && b.empty()) return true;
  if (a.size() != b.size()) return false;
  const Device d = a.back();
  a.pop_back();
  const auto close = [](double x, double y) { return std::abs(x - y) < 1e-6; };
  for (std::size_t k = 0; k < b.size(); ++k) {
    if (b[k].p != d.p || !close(b[k].w, d.w) || !close(b[k].l, d.l)) continue;
    for (const bool swapped : {false, true}) {  // source and drain may be exchanged
      auto now = names;
      const auto fits = [&](const std::string& x, const std::string& y) {
        const auto [found, fresh] = now.try_emplace(x, y);
        if (!fresh) return found->second == y;
        return std::count_if(now.begin(), now.end(), [&](const auto& n) { return n.second == y; }) == 1;
      };
      if (!fits(d.gate, b[k].gate) || !fits(d.a, swapped ? b[k].b : b[k].a) || !fits(d.b, swapped ? b[k].a : b[k].b)) continue;
      std::vector<Device> rest = b;
      rest.erase(rest.begin() + static_cast<std::ptrdiff_t>(k));
      if (same_circuit(a, rest, now)) return true;
    }
  }
  return false;
}
