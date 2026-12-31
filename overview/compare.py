#!/usr/bin/env python3
"""Reads the adder with our parser, writes it without subcircuits, and lets ngspice simulate both. Run levels.py first."""
import subprocess, sys

subprocess.run([sys.argv[1], "build/transistors.cir", "build/flat.cir"], check=True)
original = open("build/transistors.cir").read()
control = original[original.index(".options"):].replace("build/transistors.txt", "build/flat.txt")
flat = "".join(l for l in open("build/flat.cir") if not l.startswith((".options", ".end")))
open("build/flat_run.cir", "w").write(flat + control)
subprocess.run(["ngspice", "-b", "build/flat_run.cir"], capture_output=True, check=True)
rows = [[list(map(float, l.split())) for l in open(f"build/{f}.txt").read().splitlines()[1:]] for f in ("transistors", "flat")]
assert len(rows[0]) == len(rows[1]) > 100
difference = max(abs(x - y) for a, b in zip(*rows) for x, y in zip(a, b))
print(f"{len(rows[0])} points in time, largest difference {difference:.1e} V")
assert difference < 1e-9
