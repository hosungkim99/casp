#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
**42팀 전원이 리간드를 어디에 놓았나** — 04 의 자리 센서스를 필드 전체로 확장.

04/scripts/site_census.py 는 우리 제출본 132 copy 만 분류했다.
여기서는 같은 자(尺)를 42팀 × 80 타겟 전부에 댄다. 자리 판정은 **각 팀 자신의 구조 안에서**
리간드↔단백질 접촉으로만 하므로, 팀마다 좌표계가 달라도 상관없고 대리 정답도 쓰지 않는다.

자리 정의는 04 와 동일 (03 §3 접촉 빈도에서 뽑은 것):
  exosite  ILE190 LEU192 TYR232 ASN257 LYS259 ALA260 TYR263 TYR268
  방향족 상자 PHE105 TYR106 PRO109 PHE110 LEU151 LEU153 TRP273 MET308
  아연 활성부위  촉매 Zn 6.0 A 이내 (우선 판정)

출력 tables/C_field_site_census.csv  (팀 × 타겟 × copy 한 행)
"""
import sys, os, glob, time
import numpy as np, pandas as pd

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{ROOT}/CASP_presentation/01_문제정의_성적/scripts")
from proxy_lib import read_casp_ligands
sys.path.insert(0, f"{ROOT}/CASP_presentation/04_실패사례/scripts")
from interactions import read_protein, read_cofactors, contacts_of, label

RES  = f"{ROOT}/targets/L01/L01_results"
SUB  = f"{ROOT}/targets/L01/binders/stage2_submit_final/L01"
OUT  = f"{ROOT}/CASP_presentation/05_다른그룹과의비교/tables"
OFF  = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"

off = pd.read_csv(OFF, dtype={"group_id": str})
off = off[off.assessment.str.startswith("L01")]
groups = sorted(off.group_id.unique())
targets = sorted(off.assessment.unique())
print(f"그룹 {len(groups)}개 × 타겟 {len(targets)}개")

def path_of(g, t):
    return f"{SUB}/{t}LG077_1" if g == "077" else f"{RES}/L01LG{g}/{t}LG{g}_1"

rows, t0, miss = [], time.time(), 0
for gi, g in enumerate(groups, 1):
    sub = off[off.group_id == g]
    for t in targets:
        f = path_of(g, t)
        if not os.path.exists(f):
            miss += 1; continue
        try:
            ligs = read_casp_ligands(f)
            ca, heavy, name = read_protein(f)
            zn = read_cofactors(f)
        except Exception:
            miss += 1; continue
        if not ligs or not heavy:
            miss += 1; continue
        oo = sub[sub.assessment == t].sort_values("bisy_rmsd")
        grades = oo.pose_grade.tolist(); rmsds = oo.bisy_rmsd.tolist()
        for ci, (code, els, xyz) in enumerate(ligs, 1):
            res, pol = contacts_of(xyz, els, heavy, name)
            zmin = (round(float(min(np.linalg.norm(xyz - z, axis=1).min() for z in zn)), 2)
                    if zn else None)
            lab, ex, ab = label(res, zmin)
            rows.append(dict(group=g, target=t, copy=ci, n_copies=len(ligs), site=lab,
                             exosite_overlap=ex, arobox_overlap=ab, zn_min_dist=zmin,
                             n_contacts=len(res), n_polar=len(pol),
                             grade_best=(max(grades) if len(grades) else None),
                             rmsd_best=(round(float(min(rmsds)), 2) if len(rmsds) else None)))
    print(f"  [{gi:2}/{len(groups)}] {g}  누적 {len(rows)}행  {time.time()-t0:.0f}s", flush=True)

d = pd.DataFrame(rows)
d.to_csv(f"{OUT}/C_field_site_census.csv", index=False)
print(f"\n저장: tables/C_field_site_census.csv ({len(d)}행) · 읽지 못한 제출 {miss}건")
print(d.site.value_counts().to_string())
