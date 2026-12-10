#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
그림 1 — 두 패널을 **같은 시점**으로 렌더한다.

  (A) copy 가 하나뿐인 타겟 36개에서 우리가 제출한 포즈      → 한 덩어리로 모인다
  (B) 그중 주머니 자체를 틀린 6개 타겟의 대리 정답 포즈      → 흩어져 있다

copy 가 하나면 자리를 한 번만 고를 수 있다. 그 36번의 선택 중 34번이 같은 주머니였다.
다중 copy 타겟은 두 자리를 동시에 쓰므로 혼동을 막기 위해 뺐다.

사용: python scripts/fig_overlay.py <정렬된_구조_디렉토리>
출력: figures/_fig1_a.png, _fig1_b.png   (compose_fig1.py 가 합치고 주석을 올린다)
"""
import os, glob, sys, json
import numpy as np, pandas as pd
import pymol2

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
W    = sys.argv[1] if len(sys.argv) > 1 else "/tmp/l01_aligned_all"
OUT  = f"{ROOT}/CASP_presentation/04_실패사례/figures"
os.makedirs(OUT, exist_ok=True)

REF  = "L011043"                                   # 좌표 기준 프레임
EXO  = "188+190+192+230+232+233+257+259+260+263+266+268"
ABOX = "105+106+109+110+142+151+153+273+306+307+308"
# 공식 pocket_recall = 0 — 주머니 자체를 틀린 6개 (전부 1 copy 타겟)
WRONG = ["L010123", "L010144", "L010363", "L010365", "L010939", "L011124"]

_c = pd.read_csv(f"{ROOT}/CASP_presentation/04_실패사례/tables/F_site_census.csv")
ONECOPY = sorted(_c[_c.n_copies == 1].target.unique())

with pymol2.PyMOL() as p:
    c = p.cmd
    c.set("ray_opaque_background", 1); c.bg_color("white")
    c.set("ray_shadows", 0); c.set("antialias", 2)
    c.set("cartoon_transparency", 0.62); c.set("sphere_scale", 0.5)
    c.set("ambient", 0.25); c.set("specular", 0.12)

    c.load(f"{W}/{REF}_ours/prot.pdb", "prot")
    c.hide("everything"); c.show("cartoon", "prot"); c.color("gray85", "prot")
    zn = glob.glob(f"{W}/{REF}_ours/zn.mol")
    if zn:
        c.load(zn[0], "zn"); c.show("spheres", "zn"); c.color("purple", "zn")

    c.select("exo",  f"prot and resi {EXO}")
    c.select("abox", f"prot and resi {ABOX}")
    c.show("sticks", "exo");  c.color("skyblue",   "exo and elem C")
    c.show("sticks", "abox"); c.color("palegreen", "abox and elem C")
    c.set("stick_radius", 0.07, "exo or abox")
    for el, col in (("O", "red"), ("N", "blue"), ("S", "yellow")):
        c.color(col, f"(exo or abox) and elem {el}")
    c.deselect()

    n_ours = 0
    for t in ONECOPY:
        for f in sorted(glob.glob(f"{W}/{t}_ours/lig*.mol")):
            nm = f"o_{t}"; c.load(f, nm); c.show("sticks", nm)
            c.color("orange", nm); c.set("stick_radius", 0.14, nm); n_ours += 1
    n_ref = 0
    for t in WRONG:
        for f in sorted(glob.glob(f"{W}/{t}_ref/lig*.mol")):
            nm = f"r_{t}"; c.load(f, nm); c.show("sticks", nm)
            c.color("marine", nm); c.set("stick_radius", 0.22, nm); n_ref += 1

    c.orient("prot"); c.turn("y", 30); c.turn("x", 10); c.zoom("prot", 1.02)
    view = c.get_view()

    def centre(sel):
        m = c.get_model(sel)
        return (np.array([a.coord for a in m.atom]).mean(0).tolist() if m.atom else None)
    info = {"exo": centre("exo"), "abox": centre("abox"), "zn": centre("zn")}

    # (A) 우리 포즈만
    c.disable("r_*"); c.enable("o_*"); c.set_view(view)
    c.png(f"{OUT}/_fig1_a.png", width=1500, height=1350, dpi=200, ray=1)
    # (B) 대리 정답만
    c.disable("o_*"); c.enable("r_*"); c.set_view(view)
    c.png(f"{OUT}/_fig1_b.png", width=1500, height=1350, dpi=200, ray=1)

    # 주석 위치용 순색 마커 (같은 시점)
    c.disable("r_*"); c.hide("everything"); c.bg_color("white")
    MARK = {"exo": (1., 0., 0.), "abox": (0., 1., 0.), "zn": (0., 0., 1.)}
    for k, col in MARK.items():
        if not info[k]: continue
        c.pseudoatom(f"m_{k}", pos=info[k]); c.show("spheres", f"m_{k}")
        c.set("sphere_scale", 1.0, f"m_{k}")
        c.set_color(f"c_{k}", list(col)); c.color(f"c_{k}", f"m_{k}")
    c.set_view(view)
    c.png(f"{OUT}/_fig1_marks.png", width=1500, height=1350, dpi=200, ray=1)
    json.dump(info, open(f"{OUT}/_fig1_sites.json", "w"))

print(f"(A) 1 copy 우리 포즈 {n_ours}개 / (B) 주머니를 틀린 타겟의 대리 정답 {n_ref}개")
