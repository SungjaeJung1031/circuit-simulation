#!/usr/bin/env python3
"""Fits small transistor models to the curves of BSIM4, as ngspice calculates them with its default parameters.
Each stage adds one effect. Writes stages.json. The defaults belong to no real process.
    python3 models/fit.py"""
import json, os, re, subprocess, sys, tempfile
import numpy as np
from scipy.optimize import least_squares

UT = 1.380649e-23 * 300.15 / 1.602176634e-19
W, L = 1e-6, 90e-9


def bsim(kind, vb):  # drain currents for vgs = 0 ... 1.2 (rows) and vds = 0 ... 1.2 (columns), all without the sign of a PMOS
    s = "-" if kind == "pmos" else ""
    f = tempfile.NamedTemporaryFile("w", suffix=".cir", delete=False)
    f.write(f"t\n.model m {kind} level=14 version=4.8\nvd d 0 0\nvg g 0 0\nvb b 0 {vb if kind == 'nmos' else -vb}\nm1 d g 0 b m w={W} l={L}\n.options gmin=1e-20 abstol=1e-18 reltol=1e-6\n.control\nset wr_singlescale\nset numdgt=12\ndc vd 0 {s}1.2 {s}0.05 vg 0 {s}1.2 {s}0.05\nwrdata {f.name}.txt i(vd)\n.endc\n.end\n")
    f.close()
    subprocess.run(["ngspice", "-b", f.name], capture_output=True)
    y = np.array([[float(x) for x in l.split()] for l in open(f.name + ".txt")])
    os.remove(f.name), os.remove(f.name + ".txt")
    return np.abs(y[:, 1]).reshape(25, 25)


def soft(x):  # 0 for very negative x, x for large ones, and smooth between
    return np.where(x > 40, x, np.log1p(np.exp(np.minimum(x, 40))))


def level1(p, vgs, vds, vbs=0):
    over, rise = vgs - p["vto"], 1 + p["lambda"] * vds
    return np.where(over <= 0, 0, np.where(over <= vds, over ** 2 / 2, (over - vds / 2) * vds)) * p["beta"] * rise


def smooth(p, vgs, vds, vbs=0):
    n = p["n"]
    vt = p["vto"] - p.get("sigma", 0) * vds + p.get("gamma", 0) * (np.sqrt(p.get("phi", 0.8) - vbs) - np.sqrt(p.get("phi", 0.8)))
    over = 2 * n * UT * soft((vgs - vt) / (2 * n * UT))  # n times the voltage that fills the channel at the source
    vc = p.get("vc", 1e9)
    vsat = over / n * 2 / (1 + np.sqrt(1 + 2 * over / n / vc)) + 4 * UT  # where the current saturates
    x = vds / vsat
    veff = vds / (1 + x ** 4) ** 0.25
    far = 2 * n * UT * soft((vgs - vt - n * veff) / (2 * n * UT))
    current = p["beta"] / (2 * n) * (over ** 2 - far ** 2)
    return current * (1 + p["lambda"] * np.log(1 + (vds - veff) / vsat)) / (1 + veff / vc) / (1 + p.get("theta", 0) * over)


STAGES = [
    ("level 1", level1, {"vto": 0.4, "beta": 2e-3, "lambda": 0.1}),
    ("never quite off", smooth, {"vto": 0.4, "beta": 2e-3, "lambda": 0.1, "n": 1.3}),
    ("speed limit", smooth, {"vto": 0.4, "beta": 2e-3, "lambda": 0.1, "n": 1.3, "vc": 0.8}),
    ("the drain helps", smooth, {"vto": 0.4, "beta": 2e-3, "lambda": 0.1, "n": 1.3, "vc": 0.8, "sigma": 0.05}),
    ("a rough surface", smooth, {"vto": 0.4, "beta": 3e-3, "lambda": 0.1, "n": 1.3, "vc": 0.8, "sigma": 0.05, "theta": 0.3}),
]
v = np.arange(25) * 0.05
VG, VD = np.meshgrid(v, v, indexing="ij")


def fit(model, start, target, vbs=0):
    names = list(start)
    top = target.max()
    def error(q):
        p = dict(zip(names, np.exp(q)))
        i = model(p, VG, VD, vbs)[:, 1:]
        t = target[:, 1:]
        linear = (i - t) / (t + 0.02 * top)
        if model is level1: return linear.ravel()
        return np.concatenate([linear.ravel(), 0.3 * np.log(np.maximum(i, 1e-15) / np.maximum(t, 1e-15)).ravel()])
    best = min((least_squares(error, np.log(np.array(list(start.values())) * f), max_nfev=2000) for f in (1, 0.7, 1.4)), key=lambda r: r.cost)
    return dict(zip(names, np.exp(best.x)))


def errors(model, p, target, vbs=0):
    i, on = model(p, VG, VD, vbs), (VG >= 0.5) & (VD >= 0.1)
    return float(np.mean(np.abs(i - target)[on] / target[on])), float(np.abs(i - target)[on].max() / target.max())


if __name__ == "__main__":
    out = {}
    for kind in ("nmos", "pmos"):
        target = bsim(kind, 0)
        out[kind] = {"bsim4": target.tolist(), "stages": []}
        for name, model, start in STAGES:
            p = fit(model, start, target)
            a, b = errors(model, p, target)
            off = float(model(p, np.array(0.0), np.array(1.2)))
            print(f"{kind} {name:16s} mean {a * 100:5.1f}%  worst {b * 100:5.1f}% of the largest current, off {off:.2e} A (BSIM4 {target[0, 24]:.2e})", {k: float(f"{x:.4g}") for k, x in p.items()})
            out[kind]["stages"].append({"name": name, "p": p, "mean": a, "worst": b, "off": off})
        body = {vb: bsim(kind, vb) for vb in (-0.3, -0.6)}
        relative = lambda i, t: ((i - t) / (t + 0.02 * t.max()))[:, 1:].ravel()
        g = least_squares(lambda q: np.concatenate([relative(smooth({**p, "gamma": q[0], "phi": 0.8}, VG, VD, vb), t) for vb, t in body.items()]), [0.2]).x[0]
        p = {**p, "gamma": float(g), "phi": 0.8}
        out[kind]["model"] = p
        print(f"{kind} body: gamma {g:.4f}, mean", ", ".join(f"{errors(smooth, p, t, vb)[0] * 100:.1f}% at {vb} V" for vb, t in body.items()))
        # Per width and length, as the program expects it: kp instead of beta. The oxide is 3 nm thick, like that of BSIM4.
        # cov and cj are the values that BSIM4 uses: cgso + cf, and the mean of capbs and capbd in the inverter.
        print(f".model {kind[0]} {kind} (level=100 vto={'-' if kind == 'pmos' else ''}{p['vto']:.4g} kp={p['beta'] * L / W:.4g} n={p['n']:.4g} vc={p['vc']:.4g} sigma={p['sigma']:.4g} theta={p['theta']:.4g}")
        print(f"+ lambda={p['lambda']:.4g} gamma={g:.4g} phi=0.8 tox=3n cov=1.144n cj=0.9n)")
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stages.json"), "w"))
