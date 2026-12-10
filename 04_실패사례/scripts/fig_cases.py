#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""사례 5개의 구조 패널을 PyMOL로 렌더한다 (주석은 compose_cases.py 에서).

같은 주머니 안에서 어긋난 사례는 가까이, 주머니를 통째로 틀린 사례는 단백질 전체를 담는다.
"""
import os, sys, glob
import pymol2

W   = sys.argv[1] if len(sys.argv) > 1 else "/tmp/l01_aligned_all"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(OUT, exist_ok=True)
ORANGE, BLUE = "orange", "slate"
EXO  = [190, 192, 232, 257, 259, 260, 263, 268]
ABOX = [105, 106, 109, 110, 151, 153, 273, 308]


def setup(c):
    c.set("ray_opaque_background", 1); c.bg_color("white")
    c.set("ray_shadows", 0); c.set("antialias", 2)
    c.set("cartoon_transparency", 0.72); c.set("stick_radius", 0.15)
    c.set("sphere_scale", 0.42); c.set("ambient", 0.3); c.set("specular", 0.12)
    c.set("label_size", 15); c.set("label_color", "gray30")


def color_het(c, sel, carbon):
    c.color(carbon, f"({sel}) and elem C")
    for el, col in (("O", "red"), ("N", "blue"), ("S", "yellow"),
                    ("F", "palecyan"), ("ZN", "purple")):
        c.color(col, f"({sel}) and elem {el}")


def panel(target, out, zoom_sel="o* or r*", buf=5.0, turn=(0, 0),
          res_label=(), wide=False):
    with pymol2.PyMOL() as p:
        c = p.cmd; setup(c)
        c.load(f"{W}/{target}_ours/prot.pdb", "prot")
        c.hide("everything"); c.show("cartoon", "prot"); c.color("gray85", "prot")

        for i, f in enumerate(sorted(glob.glob(f"{W}/{target}_ours/lig*.mol")), 1):
            c.load(f, f"o{i}"); c.show("sticks", f"o{i}"); color_het(c, f"o{i}", ORANGE)
        for i, f in enumerate(sorted(glob.glob(f"{W}/{target}_ref/lig*.mol")), 1):
            c.load(f, f"r{i}"); c.show("sticks", f"r{i}"); color_het(c, f"r{i}", BLUE)
            c.set("stick_radius", 0.12, f"r{i}")
        zn = f"{W}/{target}_ours/zn.mol"
        if os.path.exists(zn):
            c.load(zn, "zn"); c.show("spheres", "zn"); c.color("purple", "zn")

        if res_label:
            sel = "prot and resi " + "+".join(str(r) for r in res_label)
            c.show("sticks", f"({sel}) and sidechain")
            color_het(c, sel, "palegreen")
            c.set("stick_radius", 0.10, sel)
            if not wide:
                for r in res_label:
                    c.label(f"prot and resi {r} and name CA", '"%s%s" % (resn, resi)')

        c.orient(zoom_sel)
        if turn[0]: c.turn("y", turn[0])
        if turn[1]: c.turn("x", turn[1])
        c.zoom(zoom_sel, buf)
        if wide:
            c.set("stick_radius", 0.26, "o* or r*")
        c.png(out, width=1500, height=1200, dpi=200, ray=1)
        print("  ", os.path.basename(out))


# ① 같은 주머니, 눈금 하나 차이
panel("L010322", f"{OUT}/_c_L010322.png", buf=4.2, turn=(10, 0), res_label=EXO[:6])
# ② 주머니를 통째로 틀림 — 단백질 전체
panel("L010123", f"{OUT}/_c_L010123.png", buf=7.0, turn=(30, 10),
      res_label=EXO[:4] + ABOX[:4], wide=True)
# ③ 주머니는 완벽, 자세만 어긋남
panel("L010738", f"{OUT}/_c_L010738.png", buf=4.2, turn=(10, 0), res_label=EXO[:6])
# ④ 유일한 진짜 생성 실패 — 단백질 전체
panel("L010363", f"{OUT}/_c_L010363.png", buf=7.0, turn=(30, 10),
      res_label=EXO[:4] + ABOX[:4], wide=True)
# ⑤ 우리와 1등 팀이 같은 자리에서 함께 틀림
panel("L011057", f"{OUT}/_c_L011057.png", buf=4.2, turn=(10, 0), res_label=EXO[:6])
print("done")
