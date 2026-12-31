#!/usr/bin/env python3
"""Makes random linear circuits, and compares our voltages and currents with those of ngspice.
    python3 tools/compare_op.py build/op"""
import random, re, subprocess, sys, tempfile

random.seed(7)
worst, unknowns = 0, 0
for number in range(200):
    nodes = random.randint(2, 20)
    lines, count = [f"random circuit {number}", f"V1 n1 0 {random.uniform(-9, 9):.4f}"], 0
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
    text = "\n".join(lines) + "\n"
    names = [f"v(n{i})" for i in range(1, nodes + 1) if re.search(rf"\bn{i}\b", text)] + [f"i({l.split()[0].lower()})" for l in lines[1:] if l[0] in "VL"]
    with tempfile.NamedTemporaryFile("w", suffix=".cir") as f:
        f.write(text + ".options reltol=1e-9 abstol=1e-15 vntol=1e-12 gmin=1e-18 numdgt=12\n.control\nset numdgt=12\nop\n" + "".join(f"print {n}\n" for n in names) + ".endc\n.end\n")
        f.flush()
        theirs = dict(re.findall(r"^([vi]\(\S+\)) = (\S+)", subprocess.run(["ngspice", "-b", f.name], capture_output=True, text=True).stdout, re.M))
        ours = dict(re.findall(r"^([vi]\(\S+\)) = (\S+)", subprocess.run([sys.argv[1], f.name], capture_output=True, text=True, check=True).stdout, re.M))
    for n in names:
        a, b = float(ours[n]), float(theirs[n])
        difference = abs(a - b) / max(1, abs(b))
        if difference > worst:
            worst, where = difference, (number, n, a, b)
        unknowns += 1
print(f"200 circuits, {unknowns} voltages and currents, largest difference {worst:.1e} {where}")
assert worst < 1e-6
