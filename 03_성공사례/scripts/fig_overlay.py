#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""그림 1 — 성공 29개의 리간드를 한 화면에 겹친다. '성공은 모두 한 자리에서 났다'."""
import os, glob, sys
import pymol2

W = sys.argv[1] if len(sys.argv) > 1 else "/tmp/l01_aligned"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(OUT, exist_ok=True)
REF = "L011043"
EXO = "190+192+232+233+257+259+260+263+268+188"      # 합의 결합자리
ZNS = "315+316+319+334"                              # 아연 배위 주변

with pymol2.PyMOL() as p:
    c = p.cmd
    c.set("ray_opaque_background", 1); c.bg_color("white")
    c.set("ray_shadows", 0); c.set("antialias", 2)
    c.set("cartoon_transparency", 0.55); c.set("stick_radius", 0.13)
    c.set("sphere_scale", 0.45); c.set("ambient", 0.25); c.set("specular", 0.15)

    c.load(f"{W}/{REF}_ours/prot.pdb", "prot")
    c.hide("everything"); c.show("cartoon", "prot")
    c.color("gray80", "prot")

    n = 0
    for d in sorted(glob.glob(f"{W}/L01*_ours")):
        t = os.path.basename(d).split("_")[0]
        for f in sorted(glob.glob(f"{d}/lig*.mol")):
            nm = f"l_{t}_{os.path.basename(f)[:-4]}"
            c.load(f, nm); c.show("sticks", nm); c.color("orange", nm)
            c.set("stick_radius", 0.11, nm); n += 1
    zn = glob.glob(f"{W}/{REF}_ours/zn.mol")
    if zn:
        c.load(zn[0], "zn"); c.show("spheres", "zn"); c.color("purple", "zn")

    # 결합자리 강조
    c.select("exo", f"prot and resi {EXO}")
    c.show("sticks", "exo and not (name C+N+O)"); c.color("skyblue", "exo and elem C")
    c.select("znsite", f"prot and resi {ZNS}")
    c.show("sticks", "znsite and not (name C+N+O)"); c.color("salmon", "znsite and elem C")
    for el, col in (("O", "red"), ("N", "blue"), ("S", "yellow")):
        c.color(col, f"(exo or znsite) and elem {el}")
        c.color(col, f"(l_* ) and elem {el}")
    c.color("palecyan", "l_* and elem F")
    c.deselect()

    c.orient("prot")
    c.turn("y", 30); c.turn("x", 10)
    c.zoom("prot", 1.0)
    c.set("ray_trace_mode", 0)
    c.png(f"{OUT}/_fig1_raw.png", width=1700, height=1300, dpi=200, ray=1)

    # 좌표 → 화면 위치 (주석 달 자리 계산용)
    import numpy as np, json
    def centre(sel):
        m = c.get_model(sel)
        if not m.atom: return None
        a = np.array([at.coord for at in m.atom]); return a.mean(0).tolist()
    info = {"exo": centre("exo"), "zn": centre("zn"),
            "second": centre("prot and resi 105+106+109+110+151+153+273+308")}
    json.dump(info, open(f"{OUT}/_fig1_sites.json", "w"))
    # 주석 위치를 픽셀로 얻기 위한 마커 렌더 (같은 시점)
    view = c.get_view()
    c.hide("everything")
    c.set("ray_opaque_background", 1); c.bg_color("white")
    marks = {"exo": (0., 0., 1.), "second": (0., 1., 0.), "zn": (1., 0., 0.)}
    for k, col in marks.items():
        if not info[k]: continue
        c.pseudoatom(f"m_{k}", pos=info[k])
        c.show("spheres", f"m_{k}"); c.set("sphere_scale", 0.8, f"m_{k}")
        c.set_color(f"c_{k}", list(col)); c.color(f"c_{k}", f"m_{k}")
    c.set_view(view)
    c.png(f"{OUT}/_fig1_marks.png", width=1700, height=1300, dpi=200, ray=1)
print("ok")
