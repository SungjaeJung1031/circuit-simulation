// Places the gates of a circuit in several ways, and connects them with wires.
//   build/place_route [--layers n] [--rounds n] [--drawing file.json] layout/mult8.gates
#include <chrono>
#include <cstdio>
#include <exception>
#include <fstream>
#include <string>

#include "circuit/route.hpp"

int main(int argc, char** argv) try {
  int layers = 4, rounds = 30;
  std::string file, drawing;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--layers" && i + 1 < argc) layers = std::stoi(argv[++i]);
    else if (a == "--rounds" && i + 1 < argc) rounds = std::max(1, std::stoi(argv[++i]));
    else if (a == "--drawing" && i + 1 < argc) drawing = argv[++i];
    else file = a;
  }
  std::ifstream in(file);
  if (!in) throw std::runtime_error("usage: place_route [--layers n] [--rounds n] [--drawing file.json] circuit.gates");
  const Design d = read_gates(in);
  const int side = side_for(d);
  std::printf("%zu gates, %zu pads, %zu nets, %d x %d places\n", d.cells.size() - d.pads, d.pads, d.nets.size(), side, side);
  std::printf("%-22s %10s %9s | %9s %7s %9s %9s\n", "placement", "box length", "seconds", "wires", "vias", "conflicts", "seconds");

  using Clock = std::chrono::steady_clock;
  const auto seconds = [](Clock::time_point since) { return std::chrono::duration<double>(Clock::now() - since).count(); };
  std::ofstream json;
  if (!drawing.empty()) json.open(drawing), json << "{\"side\":" << side << ",\"tracks\":" << tracks;
  for (const std::string how : {"random", "springs", "springs + annealing", "random + annealing"}) {
    std::mt19937 random(1);
    Placement at = place_pads(d, side);
    auto begin = Clock::now();
    if (how.starts_with("random")) place_randomly(d, at, side, random);
    else pull(d, at, side), spread(d, at, side);
    if (how.ends_with("annealing")) anneal(d, at, side, random, how[0] == 's' ? 1.0 : side / 2.0);
    const double placing = seconds(begin);
    begin = Clock::now();
    Router router(d, at, side, layers);
    const bool done = router.run(rounds);
    const Routing& r = router.result();
    if (done && !mistake(r).empty()) throw std::runtime_error(mistake(r));
    const Wires w = measure(r);
    std::printf("%-22s %10.0f %9.2f | %9ld %7ld %9d %9.2f  rounds:", how.c_str(), wire_length(d, at) * tracks, placing, w.total, w.vias, r.conflicts.back(), seconds(begin));
    for (const int c : r.conflicts) std::printf(" %d", c);
    std::puts("");
    if (json.is_open()) {
      json << ",\"" << how << "\":{\"cells\":[";
      for (std::size_t c = 0; c < at.size(); ++c) json << (c ? "," : "") << "[" << at[c].x << "," << at[c].y << ",\"" << d.cells[c].kind << "\"]";
      json << "],\"wires\":[";
      bool first = true;
      for (std::size_t k = 0; k < r.pieces.size(); ++k)
        for (const auto& [a, b] : r.pieces[k]) {
          json << (first ? "" : ",") << "[" << k << "," << r.grid.x(a) << "," << r.grid.y(a) << "," << r.grid.layer(a) << "," << r.grid.x(b) << "," << r.grid.y(b) << "," << r.grid.layer(b) << "]";
          first = false;
        }
      json << "]}";
    }
  }
  if (json.is_open()) json << "}\n";
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
