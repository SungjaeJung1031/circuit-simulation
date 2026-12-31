#!/usr/bin/env python3
"""AC analysis and power grid, compared with ngspice.   compare_emir.py build/ac build/power_grid"""
import re, subprocess, sys, tempfile

PDN = """a pdn
vreg reg 0 1.2
rboard reg b1 5m
lboard b1 board 5n
cboard board b2 10u
rcb b2 0 2m
lpackage board p1 0.5n
rpackage p1 pads 5m
rgrid pads vdd 10m
cdecap vdd d1 1n
rdecap d1 0 20m
iblock vdd 0 0
"""
AMPLIFIER = """an amplifier
.model n nmos (level=1 vto=0.45 kp=300u lambda=0.1 gamma=0.4 phi=0.8 is=1e-30)
vdd vdd 0 1.8
vin in 0 0.7
rin in g 10k
cin g 0 20f
cgd g out 5f
m1 out g 0 0 n w=2u l=0.5u
rl vdd out 10k
cl out 0 50f
"""
FILTER = "a filter\nvin in 0 1\nr1 in a 1k\nl1 a out 1u\nc1 out 0 1p\nr2 out 0 5k\n"


def ngspice(text, commands, d):
    open(f"{d}/n.cir", "w").write(text + ".control\nset wr_singlescale\nset numdgt=12\n" + commands + "\n.endc\n.end\n")
    r = subprocess.run(["ngspice", "-b", f"{d}/n.cir"], capture_output=True, text=True)
    return r.stdout


ac, grid = sys.argv[1:3]
with tempfile.TemporaryDirectory() as d:
    for name, text, source, node in (("PDN", PDN, "iblock", "vdd"), ("amplifier", AMPLIFIER, "vin", "out"), ("filter", FILTER, "vin", "out")):
        open(f"{d}/c.cir", "w").write(text)
        ours = [list(map(float, l.split())) for l in subprocess.run([ac, f"{d}/c.cir", source, node, "1e5", "1e10", "20"], capture_output=True, text=True, check=True).stdout.splitlines()[1:]]
        wave = re.sub(rf"^({source} .*)$", r"\1 ac 1", text, flags=re.M)
        ngspice(wave, f"ac dec 20 1e5 1e10\nlet size = mag(v({node}))\nlet angle = 180/pi*ph(v({node}))\nwrdata {d}/n.txt size angle", d)
        theirs = [list(map(float, l.split())) for l in open(f"{d}/n.txt")]
        assert len(ours) == len(theirs) == 101
        size = max(abs(a[1] / b[1] - 1) for a, b in zip(ours, theirs))
        angle = max(abs((a[2] - b[2] + 180) % 360 - 180) for a, b in zip(ours, theirs))
        print(f"{name}: largest difference {size:.1e} of the size, {angle:.1e} degrees")
        assert size < 1e-4 and angle < 0.01
    subprocess.run([grid, "--netlist", f"{d}/g.cir"], check=True)
    text = open(f"{d}/g.cir").read()
    drops = {int(k): float(v) for k, v in re.findall(r"^\* drop (\d+) (\S+)", text, re.M)}
    out = ngspice(text, "op\nprint " + " ".join(f"v(n{k})" for k in range(0, 1681, 40)), d)
    found = {int(k): float(v) for k, v in re.findall(r"v\(n(\d+)\) = (\S+)", out)}
    assert len(found) == 43
    worst = max(abs(1.2 - v - drops[k]) for k, v in found.items())
    print(f"power grid with {len(drops)} crossings: largest difference {worst * 1e6:.2f} uV")
    assert worst < 1e-6
