#!/usr/bin/env python3
"""The same circuits with three transistor models: level 1 and level 100 in our program, BSIM4 in ngspice.
    python3 tools/compare_models.py build/tran build/op"""
import json, os, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_tran import crossings, table

FIT = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../models/stages.json")))


def models(which):
    out = ""
    for kind in ("nmos", "pmos"):
        s = "-" if kind == "pmos" else ""
        if which == "bsim4":
            out += f".model {kind[0]} {kind} level=14 version=4.8\n"
        elif which == "level 1":
            p = FIT[kind]["stages"][0]["p"]
            out += f".model {kind[0]} {kind} (level=1 vto={s}{p['vto']} kp={p['beta'] * 0.09} lambda={p['lambda']})\n"
        else:
            p = FIT[kind]["model"]
            out += f".model {kind[0]} {kind} (level=100 vto={s}{p['vto']} kp={p['beta'] * 0.09} " + " ".join(f"{k}={p[k]}" for k in ("n", "vc", "sigma", "theta", "lambda", "gamma", "phi")) + " tox=3n cov=1.144n cj=0.9n)\n"
    return out


# Level 1 has no charges here. A fixed capacitor at each input stands for them: 2/3 of the channel and the overlaps, 2.98 fF per um.
def inverter(i, a, y, which):
    return f"mp{i} {y} {a} vdd vdd p w=2u l=90n\nmn{i} {y} {a} 0 0 n w=1u l=90n\n" + (f"cg{i} {a} 0 8.9f\n" if which == "level 1" else "")


def ring(count, which, vdd):
    return f"ring\n{models(which)}vdd vdd 0 {vdd}\n" + "".join(inverter(i, f"n{i}", f"n{(i + 1) % count}", which) for i in range(count)) + "ikick 0 n0 pulse(0 50u 20p 5p 5p 20p)\n"


def run(text, stop, which, tolerance="1e-4"):
    with tempfile.NamedTemporaryFile("w", suffix=".cir") as f, tempfile.NamedTemporaryFile("r", suffix=".txt") as out:
        if which == "bsim4":
            f.write(text + f".options reltol=1e-5 chgtol=1e-19\n.control\nset wr_singlescale\nset wr_vecnames\nset numdgt=9\ntran {stop / 5000} {stop} 0 {stop / 5000}\nwrdata {out.name} v(n0) v(n1) i(vdd)\n.endc\n.end\n")
            f.flush()
            subprocess.run(["ngspice", "-b", f.name], capture_output=True, check=True)
            return table(open(out.name).read())
        f.write(text + f".tran 1p {stop}\n")
        f.flush()
        return table(subprocess.run([sys.argv[1], "--tolerance", tolerance, f.name], capture_output=True, text=True, check=True).stdout)


def leakage(which, vdd=1.2):  # an inverter whose input is 0: the NMOS is off, and its current comes from the supply
    text = f"t\n{models(which)}vdd vdd 0 {vdd}\nvin n0 0 0\n" + inverter(0, "n0", "n1", which)
    with tempfile.NamedTemporaryFile("w", suffix=".cir") as f:
        f.write(text + (".options gmin=1e-18 abstol=1e-18\n.control\nset numdgt=9\nop\nprint i(vdd)\n.endc\n.end\n" if which == "bsim4" else ""))
        f.flush()
        o = subprocess.run((["ngspice", "-b"] if which == "bsim4" else [sys.argv[2]]) + [f.name], capture_output=True, text=True).stdout
    return -float(re.search(r"i\(vdd\) = (\S+)", o).group(1))


if __name__ == "__main__":
    for vdd in (1.2, 0.9, 0.6):
        periods = {}
        for which in ("bsim4", "level 1", "level 100"):
            stop = {1.2: 0.5e-9, 0.9: 0.8e-9, 0.6: 3e-9}[vdd]
            names, times, rows = run(ring(5, which, vdd), stop, which)
            c = crossings(times, rows, names.index("v(n0)"), vdd / 2)
            c = [t for t in c if t > stop * 0.4]
            period = (c[-1] - c[0]) / (len(c) - 1) * 2
            periods[which] = period
            top = max(r[names.index("v(n0)")] for r in rows)
            print(f"supply {vdd} V, {which:9s}: one inverter {period / 10 * 1e12:6.2f} ps, highest voltage {top:.2f} V")
        assert abs(periods["level 100"] / periods["bsim4"] - 1) < 0.1
    for which in ("bsim4", "level 1", "level 100"):
        print(f"{which:9s}: an inverter at rest takes {leakage(which) * 1e9:.4f} nA")
