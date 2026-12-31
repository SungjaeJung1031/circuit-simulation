#!/usr/bin/env python3
"""Verilog -> gates, one per line: "nand out in in". Needs yosys. The results are in the repo, so this runs only for new ones."""
import json, os, subprocess, sys, tempfile

DESIGNS = {
    "adder": "module top(input [3:0] a, input [3:0] b, output [4:0] y); assign y = a + b; endmodule",
    "mult8": "module top(input [7:0] a, input [7:0] b, output [15:0] y); assign y = a * b; endmodule",
    "mult16": "module top(input [15:0] a, input [15:0] b, output [31:0] y); assign y = a * b; endmodule",
}


def gates(verilog):
    with tempfile.TemporaryDirectory() as d:
        open(f"{d}/top.v", "w").write(verilog)
        script = "read_verilog top.v; synth -flatten -top top; abc -g NAND; opt_clean; write_json top.json"
        subprocess.run(["yosys", "-q", "-p", script], cwd=d, check=True)
        top = json.load(open(f"{d}/top.json"))["modules"]["top"]
    names, out = {}, []
    for port, p in top["ports"].items():
        for i, bit in enumerate(p["bits"]):
            names[bit] = f"{port}{i}"
            out.append(("input" if p["direction"] == "input" else "output") + f" {port}{i}")
    net = lambda bit: names.setdefault(bit, f"n{len(names)}")
    for c in top["cells"].values():
        k = c["connections"]
        pins = ["Y", "A", "B"] if c["type"] == "$_NAND_" else ["Y", "A"]
        out.append(" ".join(["nand" if len(pins) == 3 else "inv"] + [net(k[p][0]) for p in pins]))
    return "\n".join(out) + "\n"


here = os.path.dirname(os.path.abspath(__file__))
for name, verilog in DESIGNS.items():
    open(f"{here}/{name}.gates", "w").write(gates(verilog))
    print(name, sum(not l.startswith(("input", "output")) for l in open(f"{here}/{name}.gates")), "gates")
