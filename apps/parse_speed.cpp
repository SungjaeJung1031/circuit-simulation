// How long does reading take, and what does the search for node names cost?
#include <chrono>
#include <cstdio>

#include "circuit/netlist.hpp"

template <class Work>
double ms(const Work& work) {
  const auto t0 = std::chrono::steady_clock::now();
  work();
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

int main() {
  for (const int n : {1'000, 10'000, 100'000, 1'000'000}) {
    std::string file = "a long line of RC pieces\n";
    for (int i = 0; i < n / 2; ++i) {
      const std::string a = std::to_string(i), b = std::to_string(i + 1);
      file += "r" + a + " n" + a + " n" + b + " 4.7k\nc" + a + " n" + b + " 0 10pF\n";
    }
    std::size_t nodes = 0;
    double hash = 1e300;
    for (int k = 0; k < 3; ++k) hash = std::min(hash, ms([&] { nodes = read_netlist(file).nodes.size(); }));
    std::printf("%8d elements, %5.1f MB: %8.1f ms, %zu nodes", n, double(file.size()) / 1e6, hash, nodes);

    // The names alone: with a hash table, and searched one after the other in a list
    std::vector<std::string> names;
    for (int i = 0; i < n / 2; ++i)
      for (const int k : {i, i + 1, i + 1, 0}) names.push_back("n" + std::to_string(k));
    std::size_t check = 0;
    std::printf("   names: table %.2f ms", ms([&] { Circuit c; for (const std::string& s : names) check += c.node(s); }));
    if (n <= 100'000)
      std::printf(", list %.1f ms", ms([&] {
        std::vector<std::string> list;
        for (const std::string& s : names) {
          const auto at = std::find(list.begin(), list.end(), s);
          check -= static_cast<std::size_t>(at - list.begin()) + 1;
          if (at == list.end()) list.push_back(s);
        }
      }));
    std::printf(" (%zu)\n", n <= 100'000 ? check : 0);
  }
}
