#!/usr/bin/env python3
"""The transistors that build/extract finds must be those that KLayout finds. Needs: pip install klayout

  compare_extract.py build/extract layout/inv.layout layout/nand.layout
"""
import re, subprocess, sys
import klayout.db as db


def klayout(file):
    layout = db.Layout()
    layout.dbu = 0.001
    top = layout.create_cell("top")
    names = ["nwell", "diff", "poly", "contact", "metal1", "via1", "metal2"]
    layers = {n: layout.layer(i + 1, 0) for i, n in enumerate(names)}
    texts = layout.layer(100, 0)
    for line in open(file):
        w = line.split("#")[0].split()
        if not w:
            continue
        if w[0] == "label":
            top.shapes(texts).insert(db.Text(w[4], db.Trans(int(w[2]), int(w[3]))))
        else:
            top.shapes(layers[w[0]]).insert(db.Box(*map(int, w[1:])))
    l2n = db.LayoutToNetlist(db.RecursiveShapeIterator(layout, top, []))
    r = {n: l2n.make_layer(layers[n], n) for n in names}
    text = l2n.make_text_layer(texts, "text")
    for kind, region in (("n", r["diff"] - r["nwell"]), ("p", r["diff"] & r["nwell"])):
        gate, sd = region & r["poly"], region - r["poly"]
        l2n.extract_devices(db.DeviceExtractorMOS3Transistor(kind), {"SD": sd, "G": gate, "P": r["poly"]})
        l2n.register(sd, "sd" + kind)
        l2n.connect(sd)
        l2n.connect(sd, r["contact"])
    for n in ("poly", "contact", "metal1", "via1", "metal2"):
        l2n.connect(r[n])
    for a, b in (("poly", "contact"), ("contact", "metal1"), ("metal1", "via1"), ("via1", "metal2")):
        l2n.connect(r[a], r[b])
    l2n.connect(r["metal1"], text)
    l2n.extract_netlist()
    out = []
    for c in l2n.netlist().each_circuit():
        for d in c.each_device():
            net = lambda t: (d.net_for_terminal(t).name or "?") if d.net_for_terminal(t) else "?"
            v = lambda p: d.parameter(p)
            ends = sorted([(net("S"), round(v("AS"), 4), round(v("PS"), 3)), (net("D"), round(v("AD"), 4), round(v("PD"), 3))])
            out.append((d.device_class().name, net("G"), round(v("W"), 4), round(v("L"), 4), ends))
    return sorted(out)


for file in sys.argv[2:]:
    ours = []
    for l in subprocess.run([sys.argv[1], file], capture_output=True, text=True, check=True).stdout.splitlines():
        if not l.startswith("m"):
            continue
        w = l.split()
        v = {k: float(x[:-1]) for k, x in re.findall(r"(\w+)=(\S+)", l)}
        name = lambda n: "?" if re.fullmatch(r"n\d+", n) else n
        ends = sorted([(name(w[1]), round(v["ad"], 4), round(v["pd"], 3)), (name(w[3]), round(v["as"], 4), round(v["ps"], 3))])
        ours.append((w[5], name(w[2]), round(v["w"], 4), round(v["l"], 4), ends))
    theirs = klayout(file)
    assert sorted(ours) == theirs, f"{file}\nours   {sorted(ours)}\ntheirs {theirs}"
    print(f"{file}: {len(ours)} transistors, all sizes and connections as in KLayout")
