#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""사례 4개의 구조 패널을 PyMOL로 렌더한다 (주석은 compose_cases.py 에서)."""
import os, sys, glob
import pymol2

W = sys.argv[1] if len(sys.argv) > 1 else "/tmp/l01_aligned"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(OUT, exist_ok=True)
ORANGE, BLUE, RED = "orange", "slate", "firebrick"


def setup(c):
    c.set("ray_opaque_background", 1); c.bg_color("white")
    c.set("ray_shadows", 0); c.set("antialias", 2)
    c.set("cartoon_transparency", 0.72); c.set("stick_radius", 0.15)
    c.set("sphere_scale", 0.42); c.set("ambient", 0.3); c.set("specular", 0.12)
    c.set("label_size", 15); c.set("label_color", "gray30")
    c.set("dash_width", 2.2); c.set("dash_gap", 0.35); c.set("dash_color", "gray40")


def color_het(c, sel, carbon):
    c.color(carbon, f"({sel}) and elem C")
    for el, col in (("O", "red"), ("N", "blue"), ("S", "yellow"),
                    ("F", "palecyan"), ("ZN", "purple")):
        c.color(col, f"({sel}) and elem {el}")


def panel(target, out, mode="compare", zoom_sel=None, turn=(0, 0), buf=5.0,
          res_label=None):
    with pymol2.PyMOL() as p:
        c = p.cmd; setup(c)
        c.load(f"{W}/{target}_ours/prot.pdb", "prot")
        c.hide("everything"); c.show("cartoon", "prot"); c.color("gray85", "prot")

        ours = sorted(glob.glob(f"{W}/{target}_ours/lig*.mol"))
        for i, f in enumerate(ours, 1):
            c.load(f, f"o{i}"); c.show("sticks", f"o{i}")
        zn = f"{W}/{target}_ours/zn.mol"
        if os.path.exists(zn):
            c.load(zn, "zn"); c.show("spheres", "zn"); c.color("purple", "zn")

        if mode == "compare":
            for i in range(1, len(ours)+1):
                color_het(c, f"o{i}", ORANGE)
            refs = sorted(glob.glob(f"{W}/{target}_ref/lig*.mol"))
            for i, f in enumerate(refs, 1):
                c.load(f, f"r{i}"); c.show("sticks", f"r{i}")
                color_het(c, f"r{i}", BLUE)
                c.set("stick_radius", 0.11, f"r{i}")
        else:                                   # two copies of ours, 색 다르게
            color_het(c, "o1", RED)             # 아연 쪽 (틀림)
            color_het(c, "o2", ORANGE)          # exosite (맞음)

        if res_label:
            sel = "prot and resi " + "+".join(str(r) for r in res_label)
            c.show("sticks", f"({sel}) and sidechain")
            color_het(c, sel, "palegreen")
            c.set("stick_radius", 0.10, sel)
            for r in res_label:
                c.label(f"prot and resi {r} and name CA", '"%s%s" % (resn, resi)')

        c.orient(zoom_sel or "o*")
        if turn[0]: c.turn("y", turn[0])
        if turn[1]: c.turn("x", turn[1])
        c.zoom(zoom_sel or "o*", buf)
        c.png(out, width=1500, height=1200, dpi=200, ray=1)
        print("  ", os.path.basename(out))


EXO = [190, 232, 257, 259, 268]
panel("L011177", f"{OUT}/_c_L011177.png", mode="two", zoom_sel="o* or zn", buf=2.5,
      turn=(20, 0), res_label=[315, 316, 232, 259, 268])
panel("L011043", f"{OUT}/_c_L011043.png", buf=5.0, turn=(15, 0), res_label=EXO)
panel("L010210", f"{OUT}/_c_L010210.png", buf=5.0, turn=(15, 0), res_label=EXO)
panel("L011160", f"{OUT}/_c_L011160.png", buf=3.5, turn=(25, 0),
      res_label=[232, 259, 268, 106, 110, 273])
print("done")
