# circuit-simulation

Companion code for the circuit simulation posts on
[Scientific Computing](https://sungjaejung1031.github.io/blog/scientific-computing/). Everything is based on
textbooks and open source tools. The transistor values are generic and belong to no real process.

| Topic | Code | Post |
|---|---|---|
| One adder as Verilog, gates, transistors and with wires | [`overview/`](overview) | [How a chip is simulated before it exists](https://sungjaejung1031.github.io/blog/scientific-computing/chip-simulation) |

```sh
sudo apt install yosys iverilog ngspice
cd overview && python3 levels.py
```

MIT license.
