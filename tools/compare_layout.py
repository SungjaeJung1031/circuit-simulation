#!/usr/bin/env python3
"""Gates with wires: is the slowest path of our timing analysis really longer than everything that ngspice sees with BSIM4 transistors?

  compare_layout.py build/layout_speed layout/adder.gates    (a few seconds; mult8.gates needs some minutes)
"""
import random, re, subprocess, sys, tempfile

VDD = 1.2


def inputs(bits, pairs, every):
    out = ""
    for which, port in enumerate("ab"):
        for i in range(bits):
            points, before = ["0 0"], 0
            for k, pair in enumerate(pairs):
                now = pair[which] >> i & 1
                if now != before:
                    points += [f"{k * every:.6g} {before * VDD}", f"{k * every + 4e-11:.6g} {now * VDD}"]
                    before = now
            out += f"v{port}{i} {port}{i} 0 pwl({' '.join(points)})\n"
    return out


program, gates = sys.argv[1:3]
text = open(gates).read()
bits, outputs = text.count("input a"), text.count("output y")
multiply = "mult" in gates
random.seed(3)
top = 2 ** bits - 1
pairs = [(0, 0), (top, 0), (top, 1), (top, 0)] if not multiply else [(0, 0), (top, top), (0, top), (top, top // 2 + 2)]
pairs += [(random.randint(0, top), random.randint(0, top)) for _ in range(16)]
every = 5e-9 if multiply else 1.5e-9
slowest = {}
with tempfile.TemporaryDirectory() as d:
    log = subprocess.run([program, "--netlist", f"{d}/net", gates], capture_output=True, text=True, check=True).stdout
    analysis = {m[1]: float(m[2]) for m in re.finditer(r"^(\w+) .*slowest path +(\d+) ps", log, re.M)}
    for how in ("none", "random", "good"):
        s = open(f"{d}/net-{how}.cir").read()
        s = re.sub(r"\.model (\w) (\wmos) .*", r".model \1 \2 level=14 version=4.8", s) + inputs(bits, pairs, every)
        s += ".options method=gear\n.control\nset wr_singlescale\n"
        s += f"tran 10p {len(pairs) * every}\nwrdata {d}/out.txt {' '.join(f'v(y{i})' for i in range(outputs))}\n.endc\n.end\n"
        open(f"{d}/run.cir", "w").write(s)
        subprocess.run(["ngspice", "-b", f"{d}/run.cir"], capture_output=True, check=True)
        rows = [list(map(float, l.split())) for l in open(f"{d}/out.txt")]
        delay = 0
        for k, (a, b) in enumerate(pairs):
            part = [r for r in rows if k * every <= r[0] < (k + 1) * every - 1e-11]
            result = sum((v > VDD / 2) << i for i, v in enumerate(part[-1][1:]))
            assert result == (a * b if multiply else a + b), (how, a, b, result)
            for r, q in zip(part, part[1:]):
                if any((x > VDD / 2) != (y > VDD / 2) for x, y in zip(r[1:], q[1:])):
                    delay = max(delay, q[0] - k * every - 2e-11)
        slowest[how] = delay * 1e12
        print(f"{how:7s} timing analysis {analysis[how]:5.0f} ps, ngspice {slowest[how]:5.0f} ps, {len(pairs)} results right", flush=True)
        assert slowest[how] < analysis[how]
assert slowest["none"] < slowest["good"] < slowest["random"]
