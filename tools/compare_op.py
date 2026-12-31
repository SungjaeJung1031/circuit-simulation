#!/usr/bin/env python3
"""Makes random circuits, and compares our voltages and currents at rest with those of ngspice.
    python3 tools/compare_op.py build/op [overview/build/flat.cir]
The second file is the adder with 132 transistors, written by overview/compare.py."""
import random, re, subprocess, sys, tempfile

OPTIONS = ".options reltol=1e-9 abstol=1e-15 vntol=1e-12 gmin={} numdgt=12\n"
OLD = (1.380649e-23 / 1.602176634e-19) / (1.38064852e-23 / 1.6021766208e-19)


def compare(title, circuits, gmin, limit):
    worst, unknowns, where = 0, 0, None
    for number, text in enumerate(circuits):
        with tempfile.NamedTemporaryFile("w", suffix=".cir") as f:
            f.write(text)
            f.flush()
            # ngspice still has the Boltzmann constant from before 2019. n makes up for it.
            ours = dict(re.findall(r"^([vi]\(\S+\)) = (\S+)", subprocess.run([sys.argv[1], f.name], capture_output=True, text=True, check=True).stdout, re.M))
            f.seek(0)
            f.truncate()
            f.write(text.replace("dio d (", f"dio d (n={OLD:.12f} "))
            f.write(OPTIONS.format(gmin) + ".control\nset numdgt=12\nop\n" + "".join(f"print {n}\n" for n in ours) + ".endc\n.end\n")
            f.flush()
            theirs = dict(re.findall(r"^([vi]\(\S+\)) = (\S+)", subprocess.run(["ngspice", "-b", f.name], capture_output=True, text=True).stdout, re.M))
        assert ours and ours.keys() == theirs.keys(), text
        for n in ours:
            a, b = float(ours[n]), float(theirs[n])
            difference = abs(a - b) / max(1, abs(b))
            if difference > worst:
                worst, where = difference, (number, n, a, b)
            unknowns += 1
    print(f"{title}: {number + 1} circuits, {unknowns} voltages and currents, largest difference {worst:.1e} {where}")
    assert worst < limit


def linear():
    nodes = random.randint(2, 20)
    lines, count = ["random linear circuit", f"V1 n1 0 {random.uniform(-9, 9):.4f}"], 0
    any_node = lambda: random.choice(["0"] + [f"n{i}" for i in range(1, nodes + 1)])
    value = lambda: f"{10 ** random.uniform(0, 6):.4g}"
    for i in range(2, nodes + 1):  # connects every node with an earlier one
        count += 1
        kind = random.choice("RRRRRRLV")
        size = {"R": value(), "L": "1m", "V": f"{random.uniform(-3, 3):.3f}"}[kind]
        lines.append(f"{kind}t{count} n{i} n{random.randint(1, i - 1)} {size}")
    for _ in range(nodes):
        count += 1
        a, b = any_node(), any_node()
        if a != b:
            kind = random.choice("RRRRCI")
            lines.append(f"{kind}x{count} {a} {b} " + {"R": value(), "C": "1n", "I": f"{random.uniform(-1, 1):.4f}m"}[kind])
    return "\n".join(lines) + "\n"


# is=1e-30 turns off the diodes between body and channel, which our program doesn't calculate.
MODELS = """.model n nmos (level=1 vto=0.7 kp=100u lambda=0.03 gamma=0.4 phi=0.7 is=1e-30)
.model p pmos (level=1 vto=-0.8 kp=40u lambda=0.05 gamma=0.5 phi=0.7 is=1e-30)
.model dio d (is=1e-14)
"""


def curved():  # stages with transistors and diodes, each driven by an earlier one
    lines, ready = ["random circuit with transistors", "Vdd vdd 0 5", f"Vin in 0 {random.uniform(0, 5):.4f}"], ["in"]
    ohm = lambda: f"{10 ** random.uniform(3, 5):.4g}"
    size = lambda: f"w={random.uniform(1, 20):.3f}u l={random.choice([0.5, 1, 2])}u"
    for k in range(random.randint(1, 8)):
        a, b, out = random.choice(ready), random.choice(ready), f"s{k}"
        lines += random.choice([
            [f"R{k} vdd {out} {ohm()}", f"M{k} {out} {a} 0 0 n {size()}"],
            [f"R{k} {out} 0 {ohm()}", f"M{k} {out} {a} vdd vdd p {size()}"],
            [f"R{k} {out} 0 {ohm()}", f"M{k} vdd {a} {out} 0 n {size()}"],
            [f"Mp{k} {out} {a} vdd vdd p {size()}", f"Mn{k} {out} {a} 0 0 n {size()}"],
            [f"R{k} vdd {out} {ohm()}", f"Ma{k} {out} {a} m{k} 0 n {size()}", f"Mb{k} m{k} {b} 0 0 n {size()}"],
            [f"R{k} {a} {out} {ohm()}", f"D{k} {out} 0 dio"],
            [f"D{k} {a} {out} dio", f"R{k} {out} 0 {ohm()}"],
        ])
        ready.append(out)
    return "\n".join(lines) + "\n" + MODELS


def adder(path):  # random numbers at the inputs
    lines = [l for l in open(path).read().splitlines() if not l.startswith((".options", ".end"))]
    out = []
    for l in lines:
        w = l.split()
        if w and w[0][0].lower() == "v" and "pwl" in l.lower():
            l = f"{w[0]} {w[1]} {w[2]} {random.choice([0, 1.8])}"
        out.append(l.replace("level=1", "level=1 is=1e-30") if "is=" not in l else l)
    return "\n".join(out) + "\n"


random.seed(7)
compare("linear", (linear() for _ in range(200)), "1e-18", 1e-6)
compare("curved", (curved() for _ in range(200)), "1e-12", 1e-6)
if len(sys.argv) > 2:
    compare("adder", (adder(sys.argv[2]) for _ in range(20)), "1e-12", 1e-6)
