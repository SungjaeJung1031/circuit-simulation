#!/usr/bin/env python3
"""The PLL with digital gates, in our program and in ngspice (with its XSPICE part). Both use level 1 transistors.
    python3 tools/compare_mixed.py build/mixed_pll"""
import re, subprocess, sys, tempfile, time

STOP = 0.4e-6
ring = "".join(f"mp{i} r{(i + 1) % 5} r{i} ring ring p w=4u l=90n\nmn{i} r{(i + 1) % 5} r{i} 0 0 n w=2u l=90n\nc{i}r r{i} 0 20f\n" for i in range(5))
divider = "".join(f"aff{i} nq{i} c{i} null null q{i} nq{i} ff\nac{i} q{i} c{i + 1} buf\n" for i in range(4))
NETLIST = f"""a pll with xspice
.model n nmos (level=1 vto=0.25 kp=100u lambda=0.1)
.model p pmos (level=1 vto=-0.25 kp=50u lambda=0.1)
vdd vdd 0 1.2
gup vdd ctl aup 0 50u
gdown ctl 0 adown 0 50u
rup aup 0 1k
rdown adown 0 1k
r1 ctl a 3400
c1 a 0 19p
c2 ctl 0 1p
vstart start 0 0.9
rstart start ctl 10meg
mf vdd ctl ring 0 n w=20u l=90n
cr ring 0 200f
{ring}ikick 0 r0 pulse(0 100u 20p 5p 5p 50p)
vref refa 0 pulse(0 1 1n 1p 1p 6.249n 12.5n)
.model toclock adc_bridge(in_low=0.3 in_high=0.3 rise_delay=1f fall_delay=1f)
.model toref adc_bridge(in_low=0.5 in_high=0.5 rise_delay=1f fall_delay=1f)
.model ff d_dff(clk_delay=20p reset_delay=20p set_delay=20p rise_delay=1f fall_delay=1f ic=0)
.model buf d_buffer(rise_delay=1f fall_delay=1f)
.model and2 d_and(rise_delay=20p fall_delay=20p)
.model tovolt dac_bridge(out_low=0 out_high=1 out_undef=0 t_rise=20p t_fall=20p)
.model high d_pullup
aclock [r0] [c0] toclock
aref [refa] [ref] toref
aone one high
{divider}aup one ref null res up nup ff
adown one c4 null res down ndown ff
areset [up down] res and2
aout [up down] [aup adown] tovolt
"""


def ngspice():
    with tempfile.NamedTemporaryFile("w", suffix=".cir") as f:
        f.write(NETLIST + f".options reltol=1e-4\n.control\nset wr_singlescale\ntran 5p {STOP} 0 5p\nlinearize v(ctl)\nwrdata {f.name}.txt v(ctl)\n.endc\n.end\n")
        f.flush()
        t = time.time()
        r = subprocess.run(["ngspice", "-b", f.name], capture_output=True, text=True)
        try:
            return [tuple(map(float, l.split())) for l in open(f.name + ".txt")], time.time() - t
        except FileNotFoundError:
            sys.exit(r.stdout[-3000:] + r.stderr[-3000:])


if __name__ == "__main__":
    t = time.time()
    ours = [tuple(map(float, l.split())) for l in subprocess.run([sys.argv[1], str(STOP), "--level1"], capture_output=True, text=True, check=True).stdout.splitlines()]
    seconds = time.time() - t
    theirs, their_seconds = ngspice()
    step = theirs[1][0] - theirs[0][0]
    print("time (ns)   ours (V)  ngspice (V)  frequency (GHz)")
    worst = 0
    for t, v, f in ours:
        w = theirs[min(len(theirs) - 1, round(t * 1e-9 / step))][1]
        if t > 50: worst = max(worst, abs(v - w))
        if round(t / 12.5) % 3 == 0: print(f"{t:9.2f} {v:10.4f} {w:10.4f} {f:12.4f}")
    print(f"largest difference of the control voltage after 50 ns: {worst * 1000:.2f} mV; {seconds:.1f} s, ngspice {their_seconds:.1f} s")
    assert worst < 0.01
