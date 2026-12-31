#!/usr/bin/env python3
"""One adder on four levels: a line of Verilog, gates, transistors, and transistors with wires.

Needs yosys, iverilog and ngspice. Writes everything to build/.
"""
import json, os, random, re, subprocess, sys, time

VDD, STEP = 1.8, 4e-9  # volts; a new pair of numbers every 4 ns
VECTORS = [(0, 0), (15, 0), (15, 1), (15, 0), (5, 3), (9, 9), (0, 0), (15, 15), (7, 9), (0, 0)]
# Generic textbook values for a transistor with a length of 0.18 um. They belong to no real process.
MODELS = """.model n nmos (level=1 vto=0.45 kp=300u lambda=0.1 gamma=0.4 phi=0.8 tox=4n cgso=0.3n cgdo=0.3n cj=1m cjsw=0.2n)
.model p pmos (level=1 vto=-0.45 kp=75u lambda=0.1 gamma=0.4 phi=0.8 tox=4n cgso=0.3n cgdo=0.3n cj=1m cjsw=0.2n)
.subckt inv a y vdd
mp y a vdd vdd p w=2u l=0.18u ad=1p as=1p pd=4u ps=4u
mn y a 0 0 n w=0.6u l=0.18u ad=0.3p as=0.3p pd=2u ps=2u
.ends
.subckt nand a b y vdd
mp1 y a vdd vdd p w=2u l=0.18u ad=1p as=1p pd=4u ps=4u
mp2 y b vdd vdd p w=2u l=0.18u ad=1p as=1p pd=4u ps=4u
mn1 y a m 0 n w=1.2u l=0.18u ad=0.6p as=0.6p pd=3u ps=3u
mn2 m b 0 0 n w=1.2u l=0.18u ad=0.6p as=0.6p pd=3u ps=3u
.ends
"""


def run(command, **more):
    begin = time.perf_counter()
    r = subprocess.run(command, capture_output=True, text=True, **more)
    if r.returncode:
        sys.exit(f"{command}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return r.stdout + r.stderr, time.perf_counter() - begin


def gates():
    run(["yosys", "-q", "synth.ys"])
    m = json.load(open("gates.json"))["modules"]["adder"]
    os.replace("gates.json", "build/gates.json")
    names = {}
    for port in ("a", "b", "sum"):
        for i, bit in enumerate(m["ports"][port]["bits"]):
            names[bit] = f"{port}{i}"
    net = lambda bit: names.setdefault(bit, f"n{len(names)}")
    out = []
    for c in m["cells"].values():
        k = c["connections"]
        kind = {"$_NAND_": "nand", "$_NOT_": "inv"}[c["type"]]
        pins = [net(k[p][0]) for p in ("A", "B") if p in k]
        out.append((kind, pins, net(k["Y"][0])))
    return out


def loads(cells):
    n = {}
    for _, pins, _ in cells:
        for p in pins:
            n[p] = n.get(p, 0) + 1
    return n


def pwl(bit, which, vectors):
    points, before = ["0 0"], 0
    for k, v in enumerate(vectors):
        now = v[which] >> bit & 1
        if now != before:
            t = k * STEP
            points += [f"{t:.12g} {before * VDD}", f"{t + 5e-11:.12g} {now * VDD}"]
            before = now
    return " ".join(points)


def spice(cells, wire, file, vectors=VECTORS):
    fan = loads(cells)
    s = f"* 4 bit adder, {len(cells)} gates\n{MODELS}vdd vdd 0 {VDD}\n"
    for bit in range(4):
        for which, p in enumerate("ab"):
            s += f"v{p}{bit} {p}{bit} 0 pwl({pwl(bit, which, vectors)})\n"
    for i, (kind, pins, y) in enumerate(cells):
        s += f"x{i} {' '.join(pins)} {y} vdd {kind}\n"
        if wire:
            s += f"c{i} {y} 0 {wire * max(1, fan.get(y, 1)):.4g}\n"
    for i in range(5):
        s += f"co{i} sum{i} 0 5f\n"
    outs = " ".join(f"v(sum{i})" for i in range(5))
    s += f".options method=gear\n.control\nset wr_singlescale\nset wr_vecnames\ntran 10p {len(vectors) * STEP} 0 200p\n"
    s += f"wrdata build/{file}.txt v(a0) v(b0) {outs}\nrusage all\n.endc\n.end\n"
    open(f"build/{file}.cir", "w").write(s)
    log, seconds = run(["ngspice", "-b", f"build/{file}.cir"])
    rows = [list(map(float, l.split())) for l in open(f"build/{file}.txt").read().splitlines()[1:]]
    number = lambda text: int(re.search(text + r"\s*=\s*(\d+)", log).group(1))
    return rows, dict(points=number("Accepted timepoints"), iterations=number("Total iterations"), equations=number("Circuit Equations"), seconds=seconds, log=log)


def crossings(rows, column):
    out = []
    for r, s in zip(rows, rows[1:]):
        if (r[column] - VDD / 2) * (s[column] - VDD / 2) < 0:
            out.append((r[0] + (s[0] - r[0]) * (VDD / 2 - r[column]) / (s[column] - r[column]), s[column] > r[column]))
    return out


def gate_delay(kind, load):
    """Measures one gate alone, as cell libraries are made: driven by a gate like the others, the slower input counts."""
    worst = {}
    for pins in ["in y vdd"] if kind == "inv" else ["in vdd y vdd", "vdd in y vdd"]:
        s = f"* {kind}\n{MODELS}vdd vdd 0 {VDD}\nvin a 0 pwl(0 0 1n 0 1.05n {VDD} 3n {VDD} 3.05n 0)\n"
        s += f"x0 a vdd c vdd nand\nx1 c vdd in vdd nand\nxe in vdd e vdd nand\nx2 {pins} {kind}\n"
        s += "".join(f"xl{i} vdd y z{i} vdd nand\n" for i in range(load))
        s += ".control\nset wr_singlescale\ntran 1p 5n\nwrdata build/cell.txt v(in) v(y)\n.endc\n.end\n"
        open("build/cell.cir", "w").write(s)
        run(["ngspice", "-b", "build/cell.cir"])
        rows = [list(map(float, l.split())) for l in open("build/cell.txt")]
        for (ti, _), (t, up) in zip(crossings(rows, 1), crossings(rows, 2)):
            k = "rise" if up else "fall"
            worst[k] = max(worst.get(k, 0), (t - ti) * 1e12)
    return worst


def digital(cells, delays, vectors=VECTORS):
    fan = loads(cells)
    v = "`timescale 1ps/1ps\nmodule adder(input [3:0] a, input [3:0] b, output [4:0] sum);\n"
    name = lambda n: re.sub(r"^(a|b|sum)(\d)$", r"\1[\2]", n)
    v += "wire " + ", ".join(sorted({y for _, _, y in cells if y[0] == "n"})) + ";\n"
    for i, (kind, pins, y) in enumerate(cells):
        d = delays[kind, max(1, fan.get(y, 1))]
        v += f"{'nand' if kind == 'nand' else 'not'} #({d['rise']:.0f}, {d['fall']:.0f}) g{i}({name(y)}, {', '.join(map(name, pins))});\n"
    open("build/gates.v", "w").write(v + "endmodule\n")
    t = "`timescale 1ps/1ps\nmodule test;\nreg [3:0] a, b; wire [4:0] sum; adder d(a, b, sum);\ninitial begin\n$dumpfile(\"build/gates.vcd\"); $dumpvars(1, test, d);\n"
    t += "".join(f"a = {x}; b = {y}; #{STEP * 1e12:.0f};\nif (sum !== {x + y}) $display(\"WRONG %d\", sum);\n" for x, y in vectors)
    open("build/test.v", "w").write(t + "$finish; end\nendmodule\n")
    run(["iverilog", "-g2012", "-o", "build/gates", "build/test.v", "build/gates.v"])
    log, seconds = run(["build/gates"])
    if "WRONG" in log:
        sys.exit(log)
    ids, now, waves, events = {}, 0, {i: [] for i in range(5)}, 0
    for line in open("build/gates.vcd"):
        w = line.split()
        if line.startswith("$var") and w[4] == "sum":
            ids.setdefault(w[3], "sum")
        elif line.startswith("#"):
            now = int(line[1:])
        elif line.startswith("b") and ids.get(w[1]):
            value = w[0][1:].rjust(5, "0" if w[0][1] == "1" else w[0][1])
            for i in range(5):
                if not waves[i] or waves[i][-1][1] != value[4 - i]:
                    waves[i].append((now, value[4 - i]))
        elif line[0] in "01xz" and now > 0:
            events += 1
    return waves, events, seconds


def check(rows, vectors):
    """Just before the inputs change, the outputs must show the right sum."""
    k = 0
    for before, now in zip(rows, rows[1:] + [[1e9]]):
        while k < len(vectors) and before[0] < (k + 1) * STEP - 1e-11 <= now[0]:
            if sum((before[3 + i] > VDD / 2) << i for i in range(5)) != sum(vectors[k]):
                sys.exit(f"wrong sum for {vectors[k]}")
            k += 1
    assert k == len(vectors)


def main():
    os.makedirs("build", exist_ok=True)
    cells = gates()
    kinds = {k: sum(c[0] == k for c in cells) for k in ("nand", "inv")}
    print(f"{kinds}, {4 * kinds['nand'] + 2 * kinds['inv']} transistors")
    fan = loads(cells)
    delays = {(k, n): gate_delay(k, n) for k, n in {(c[0], max(1, fan.get(c[2], 1))) for c in cells}}
    print("delay in ps:", {k: {a: round(b) for a, b in v.items()} for k, v in sorted(delays.items())})
    waves, events, seconds = digital(cells, delays)
    print(f"digital: {events} changes of a wire, {seconds * 1e3:.0f} ms with start")
    out = {"cells": cells, "digital": waves, "delays": {f"{a}{b}": v for (a, b), v in delays.items()}}
    for file, wire in (("transistors", 0), ("wires", 6e-15)):
        rows, info = spice(cells, wire, file)
        check(rows, VECTORS)
        print(file, {k: v for k, v in info.items() if k != "log"})
        out[file] = rows
        for i in range(5):
            print("  sum%d" % i, [f"{t * 1e12:.0f}{'+' if up else '-'}" for t, up in crossings(rows, 3 + i) if 2 * STEP <= t < 3 * STEP], end="")
        print()
    print("digital, 1111 + 0001:", {i: [t for t, _ in waves[i] if 8000 <= t < 12000] for i in waves})
    random.seed(1)
    many = [(0, 0)] + [(random.randrange(16), random.randrange(16)) for _ in range(999)]
    _, events, seconds = digital(cells, delays, many)
    print(f"1000 additions, digital: {events} events, {seconds * 1e3:.0f} ms")
    rows, info = spice(cells, 0, "many", many)
    check(rows, many)
    print("1000 additions, transistors:", {k: v for k, v in info.items() if k != "log"}, re.findall(r"(Matrix load time|Matrix factor time|Total analysis time[^=]*) = (\S+)", info["log"]))
    json.dump(out, open("build/levels.json", "w"))


main()
