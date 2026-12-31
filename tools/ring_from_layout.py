#!/usr/bin/env python3
"""A ring of five inverters: first with W and L only, then with everything that build/extract finds in the layout. ngspice, BSIM4.

  ring_from_layout.py build/extract layout/inv.layout
"""
import re, subprocess, sys, tempfile

METAL = 0.154  # fF per um of a wire without neighbors, from build/wire_speed. An edge counts half, since a wire has two.
text = subprocess.run(sys.argv[1:3], capture_output=True, text=True, check=True).stdout
devices = [l for l in text.splitlines() if l.startswith("m")]
metal = {n: float(e) * METAL / 2 for n, e in re.findall(r"\* metal of (\w+): .* edge (\S+) um", text)}


def period(diffusion, wires):
    s = "* ring\n.model n nmos level=14 version=4.8\n.model p pmos level=14 version=4.8\nvdd vdd 0 1.2\n.subckt inv a y vdd\n"
    for d in devices:
        s += (d if diffusion else d.split(" ad=")[0] + " ad=0 as=0 pd=0 ps=0") + "\n"
    if wires:
        s += f"ca a 0 {metal['a']:.4f}f\ncy y 0 {metal['y']:.4f}f\n"
    s += ".ends\n" + "".join(f"x{i} r{i} r{(i + 1) % 5} vdd inv\n" for i in range(5))
    s += "ikick 0 r0 pulse(0 100u 20p 5p 5p 50p)\n.control\nset wr_singlescale\ntran 0.2p 2n\n"
    with tempfile.TemporaryDirectory() as t:
        open(f"{t}/r.cir", "w").write(s + f"wrdata {t}/r.txt v(r0)\n.endc\n.end\n")
        subprocess.run(["ngspice", "-b", f"{t}/r.cir"], capture_output=True, check=True)
        rows = [list(map(float, l.split())) for l in open(f"{t}/r.txt")]
    up = [a[0] + (b[0] - a[0]) * (0.6 - a[1]) / (b[1] - a[1]) for a, b in zip(rows, rows[1:]) if a[1] < 0.6 <= b[1] and a[0] > 5e-10]
    return (up[-1] - up[0]) / (len(up) - 1) * 1e12


base = period(False, False)
print(f"W and L only:            {base:6.1f} ps")
for name, options in (("with source and drain:", (True, False)), ("with the metal, too:", (True, True))):
    p = period(*options)
    print(f"{name:24s} {p:6.1f} ps, {100 * (p / base - 1):+.0f}%")
assert period(True, True) > period(True, False) > base
