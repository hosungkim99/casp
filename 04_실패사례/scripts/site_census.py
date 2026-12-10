#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
80개 타겟 전부에서 **우리가 제출한 포즈가 어느 자리에 놓였는지** 센다.

interactions.py 와 같은 자리 정의를 쓰지만, 대리 정답을 쓰지 않는다 —
우리 제출 구조 하나만 읽어 copy 별로 자리를 붙이므로 대리 정답의 신뢰도와 무관하다.
성공 29개와 실패 51개를 같은 자로 재서 "우리 파이프라인이 늘 같은 자리를 골랐나" 를 본다.

출력 tables/F_site_census.csv  (우리 제출본 copy 하나당 한 행, 80개 타겟 전체)
"""
import sys, os
import numpy as np, pandas as pd

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{ROOT}/CASP_presentation/01_문제정의_성적/scripts")
from proxy_lib import read_casp_ligands
sys.path.insert(0, f"{ROOT}/CASP_presentation/04_실패사례/scripts")
from interactions import (read_protein, read_cofactors, contacts_of, label,
                          EXOSITE, AROBOX, CUT_ZN_SITE)

SUB = f"{ROOT}/targets/L01/binders/stage2_submit_final/L01"
T02 = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택/tables"
OUT = f"{ROOT}/CASP_presentation/04_실패사례/tables"
OFF = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"

bk  = pd.read_csv(f"{T02}/L01_buckets.csv").set_index("target")
off = pd.read_csv(OFF, dtype={"group_id": str})
off = off[(off.assessment.str.startswith("L01")) & (off.group_id == "077")]

rows = []
for t in bk.index:
    f = f"{SUB}/{t}LG077_1"
    if not os.path.exists(f):
        continue
    ligs = read_casp_ligands(f)
    ca, heavy, name = read_protein(f)
    zn = read_cofactors(f)
    oo = off[off.assessment == t]
    grades = sorted(oo.pose_grade.fillna(0).astype(int).tolist(), reverse=True)
    for ci, (code, els, xyz) in enumerate(ligs, 1):
        res, pol = contacts_of(xyz, els, heavy, name)
        zmin = (round(float(min(np.linalg.norm(xyz - z, axis=1).min() for z in zn)), 2)
                if zn else None)
        lab, ex, ab = label(res, zmin)
        rows.append(dict(target=t, copy=ci, n_copies=len(ligs),
            outcome=str(bk.loc[t, "outcome"]), ftype=str(bk.loc[t, "ftype"]),
            site=lab, exosite_overlap=ex, arobox_overlap=ab, zn_min_dist=zmin,
            n_contacts=len(res), n_polar=len(pol),
            target_grade_best=(grades[0] if grades else None),
            official_rmsd_best=(round(float(oo.bisy_rmsd.min()), 2) if len(oo) else None),
            official_rmsd_worst=(round(float(oo.bisy_rmsd.max()), 2) if len(oo) else None),
            teams_any=int(bk.loc[t, "teams_any"])))

d = pd.DataFrame(rows)
d.to_csv(f"{OUT}/F_site_census.csv", index=False)
print(f"저장: {OUT}/F_site_census.csv  ({len(d)}행, 타겟 {d.target.nunique()}개)\n")
print("우리 제출 copy 가 놓인 자리 —")
print(pd.crosstab(d.site, d.outcome, margins=True).to_string())
print("\n타겟 단위 (한 copy라도 그 자리에 놓인 타겟 수) —")
for s in sorted(d.site.unique()):
    g = d[d.site == s].groupby("outcome").target.nunique()
    print(f"  {s:14s} 성공 {int(g.get('성공',0)):2d}  실패 {int(g.get('실패',0)):2d}")
