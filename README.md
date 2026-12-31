# circuit-simulation

Companion code for the circuit simulation posts on
[Scientific Computing](https://sungjaejung1031.github.io/blog/scientific-computing/). Everything is based on
textbooks and open source tools. The transistor values are generic and belong to no real process.

| Topic | Code | Post |
|---|---|---|
| One adder as Verilog, gates, transistors and with wires | [`overview/`](overview) | [How a chip is simulated before it exists](https://sungjaejung1031.github.io/blog/scientific-computing/chip-simulation) |
| A parser for netlists | [`netlist.hpp`](include/circuit/netlist.hpp), [`flatten.cpp`](apps/flatten.cpp), [`parse_speed.cpp`](apps/parse_speed.cpp) | [Reading a netlist](https://sungjaejung1031.github.io/blog/scientific-computing/netlist-parsing) |
| From elements to a matrix and to voltages, with MOSFETs and diodes | [`stamp.hpp`](include/circuit/stamp.hpp), [`op.cpp`](apps/op.cpp), [`dense_speed.cpp`](apps/dense_speed.cpp) | [Stamping](https://sungjaejung1031.github.io/blog/scientific-computing/stamping) |
| Steps in time: three formulas, steps of the right length | [`transient.hpp`](include/circuit/transient.hpp), [`tran.cpp`](apps/tran.cpp) | [The simulation](https://sungjaejung1031.github.io/blog/scientific-computing/transient-simulation) |
| A transistor model with short-channel effects and charges, fitted to BSIM4 | [`compact.hpp`](include/circuit/compact.hpp), [`fit.py`](models/fit.py), [`compare_models.py`](tools/compare_models.py) | [Transistor models](https://sungjaejung1031.github.io/blog/scientific-computing/transistor-models) |
| A charge-pump PLL that jumps from edge to edge | [`pll.hpp`](include/circuit/pll.hpp), [`pll.cpp`](apps/pll.cpp) | [What is a PLL?](https://sungjaejung1031.github.io/blog/scientific-computing/pll) |
| A digital and an analog simulator together, and a PLL with an oscillator of transistors | [`mixed.hpp`](include/circuit/mixed.hpp), [`pll_mixed.hpp`](include/circuit/pll_mixed.hpp), [`pll_noise.cpp`](apps/pll_noise.cpp) | [Mixed-signal simulation](https://sungjaejung1031.github.io/blog/scientific-computing/mixed-signal) |
| Places for the gates, ways for the wires, and the slowest path | [`place.hpp`](include/circuit/place.hpp), [`route.hpp`](include/circuit/route.hpp), [`timing.hpp`](include/circuit/timing.hpp), [`layout/`](layout) | [Place and route](https://sungjaejung1031.github.io/blog/scientific-computing/place-and-route) |
| The circuit in a layout, the capacitance of wires, and what neighbors do | [`layout.hpp`](include/circuit/layout.hpp), [`field.hpp`](include/circuit/field.hpp), [`parasitics.hpp`](include/circuit/parasitics.hpp), [`wire_speed.cpp`](apps/wire_speed.cpp) | [Layout and parasitics](https://sungjaejung1031.github.io/blog/scientific-computing/parasitics) |
| The supply of a chip: lost voltage, current density, and an AC analysis | [`power_grid.hpp`](include/circuit/power_grid.hpp), [`ac.hpp`](include/circuit/ac.hpp), [`pdn_impedance.cpp`](apps/pdn_impedance.cpp) | [EMIR](https://sungjaejung1031.github.io/blog/scientific-computing/emir) |

## Build and test

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
build/flatten circuit.cir flat.cir   # read a netlist, and write it without subcircuits
build/op --matrix circuit.cir        # the equations and the voltages
python3 tools/compare_op.py build/op # 400 random circuits, compared with ngspice
build/tran circuit.cir               # the voltages over time, for a netlist with .tran
python3 tools/compare_tran.py build/tran
build/place_route --layers 6 layout/mult8.gates   # four placements, each with all its wires
python3 tools/compare_layout.py build/layout_speed layout/adder.gates
build/power_grid                     # lost voltage and current density in the supply of a chip
build/ac circuit.cir vin out 1e3 1e9 20   # the answer to waves of every frequency
python3 tools/compare_emir.py build/ac build/power_grid
build/extract layout/nand.layout     # the transistors in a drawing
python3 tools/compare_extract.py build/extract layout/inv.layout layout/nand.layout   # needs: pip install klayout
```

## The adder

```sh
sudo apt install yosys iverilog ngspice
cd overview && python3 levels.py
```

MIT license.
