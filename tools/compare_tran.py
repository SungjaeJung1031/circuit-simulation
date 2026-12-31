#!/usr/bin/env python3
"""Lets our program and ngspice calculate the same circuits in time, and compares the voltages.
    python3 tools/compare_tran.py build/tran [overview/build/flat.cir]
The second file is the adder with 132 transistors, written by overview/compare.py."""
import bisect, re, subprocess, sys, tempfile

# is=1e-30 turns off the diodes between body and channel, which our program doesn't calculate.
MODELS = """.model n nmos (level=1 vto=0.45 kp=300u lambda=0.1 gamma=0.4 phi=0.8 is=1e-30)
.model p pmos (level=1 vto=-0.45 kp=75u lambda=0.1 gamma=0.4 phi=0.8 is=1e-30)
.subckt inv a y vdd
mp y a vdd vdd p w=2u l=0.18u
mn y a 0 0 n w=0.6u l=0.18u
cl y 0 10f
.ends
vdd vdd 0 1.8
"""


def chain(count, stop="4n"):
    return "a chain of inverters\n" + MODELS + "vin n0 0 pulse(0 1.8 0.2n 50p 50p 1.5n)\n" + "".join(f"x{i} n{i} n{i + 1} vdd inv\n" for i in range(count)) + f".tran 1p {stop}\n"


def ring(count, stop="3n"):  # the short current makes it start
    return "a ring of inverters\n" + MODELS + "".join(f"x{i} n{i} n{(i + 1) % count} vdd inv\n" for i in range(count)) + f"ikick 0 n0 pulse(0 50u 100p 10p 10p 50p)\n.tran 1p {stop}\n"


def adder(path):  # the same capacitor at each gate, instead of those of the transistors
    lines = [l for l in open(path).read().splitlines() if not l.startswith((".options", ".end", ".model"))]
    outputs = sorted({l.split()[1] for l in lines if re.match(r"m_x\d+\.m", l)} - {"0", "vdd"})
    models = "\n".join(MODELS.splitlines()[:2])
    return "\n".join([lines[0], models] + [re.sub(r" (ad|as|pd|ps)=\S+", "", l) for l in lines[1:]] + [f"cx{i} {y} 0 10f" for i, y in enumerate(outputs)]) + "\n.tran 10p 40n\n"


CIRCUITS = {
    "low-pass filter": "t\nv1 in 0 sin(2 1 1k)\nr1 in out 4.7k\nc1 out 0 10n\n.tran 1u 5m\n",
    "rectifier": "t\nv1 ac 0 sin(0 10 50)\nd1 ac out dio\nc1 out 0 100u\nr1 out 0 1k\n.model dio d (is=1e-14)\n.tran 100u 60m\n",
    "coil and capacitor": "t\nv1 in 0 pulse(0 1 10u 1u 1u 1)\nr1 in a 10\nl1 a out 1m\nc1 out 0 100n\n.tran 1u 500u\n",
    "10 inverters": chain(10),
    "ring of 5": ring(5),
}


def table(text):
    rows = [l.split() for l in text.splitlines() if l.strip()]
    names, rows = [n.lower() for n in rows[0]], [list(map(float, r)) for r in rows[1:]]
    return names, [r[0] for r in rows], rows


def at(times, rows, column, t):
    i = min(max(bisect.bisect_left(times, t), 1), len(times) - 1)
    a, b = times[i - 1], times[i]
    return rows[i - 1][column] + (rows[i][column] - rows[i - 1][column]) * (t - a) / (b - a)


def crossings(times, rows, column, level):
    return [t0 + (t1 - t0) * (level - a[column]) / (b[column] - a[column]) for t0, t1, a, b in zip(times, times[1:], rows, rows[1:]) if (a[column] < level) != (b[column] < level)]


def run(name, text, tolerance="1e-4"):
    stop = re.search(r"\.tran \S+ (\S+)", text).group(1)
    seconds = float(stop[:-1]) * {"n": 1e-9, "u": 1e-6, "m": 1e-3}[stop[-1]]
    with tempfile.NamedTemporaryFile("w", suffix=".cir") as f, tempfile.NamedTemporaryFile("r", suffix=".txt") as out:
        f.write(text)
        f.flush()
        ours = table(subprocess.run([sys.argv[1], "--tolerance", tolerance, f.name], capture_output=True, text=True, check=True).stdout)
        nodes = [n for n in ours[0] if n.startswith("v(")]
        f.seek(0), f.truncate()
        f.write(re.sub(r"\.tran.*\n", "", text) + f".options reltol=1e-6 abstol=1e-15 vntol=1e-9 chgtol=1e-20 gmin=1e-12 numdgt=10\n.control\nset wr_singlescale\nset wr_vecnames\nset numdgt=10\ntran {seconds / 20000} {seconds} 0 {seconds / 20000}\nwrdata {out.name} {' '.join(nodes)}\n.endc\n.end\n")
        f.flush()
        subprocess.run(["ngspice", "-b", f.name], capture_output=True, text=True, check=True)
        theirs = table(open(out.name).read())
    worst, where = 0, None
    for n in nodes:
        a, b = ours[0].index(n), theirs[0].index(n)
        for t, row in zip(ours[1], ours[2]):  # at each of our points; theirs lie much closer together
            difference = abs(row[a] - at(theirs[1], theirs[2], b, t))
            if difference > worst:
                worst, where = difference, (n, t)
    return (worst, where), len(ours[1]) - 1, ours, theirs


if __name__ == "__main__":
    if len(sys.argv) > 2:
        CIRCUITS["adder"] = adder(sys.argv[2])
    for name, text in CIRCUITS.items():
        for tolerance in ("1e-3", "1e-4", "1e-5"):
            worst, steps, ours, theirs = run(name, text, tolerance)
            extra = ""
            if name.startswith("ring"):
                periods = [(c[-1] - c[1]) / (len(c) - 2) * 2 for c in (crossings(x[1], x[2], x[0].index("v(n0)"), 0.9) for x in (ours, theirs))]
                extra = f", period {periods[0] * 1e12:.3f} ps, ngspice {periods[1] * 1e12:.3f} ps"
            print(f"{name:20s} tolerance {tolerance} V: {steps:6d} steps, largest difference {worst[0]:.1e} V at {worst[1][0]}, {worst[1][1] * 1e9:.4g} ns{extra}")
        assert worst[0] < 0.01 * max(1, max(abs(v) for r in ours[2] for v in r[1:len([n for n in ours[0] if n[0] == 'v']) + 1]))
