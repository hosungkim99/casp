#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
L011177 — 대리 정답을 쓸 수 없는 타겟의 생성·선택 분석.

이 타겟은 42팀 중 우리만 맞혔으므로 **1등 팀 구조를 대리 정답으로 쓸 수 없다.**
대신 우리 제출본을 기준으로 삼는다. CASP 공식 채점이 이 copy를 BiSyRMSD 1.00 Å,
grade 3 으로 매겼으므로, 우리 제출본 자체가 정답에서 1 Å 안에 있는 기준자다.

출력: tables/S_L011177_selfref.csv
"""
import sys, glob, numpy as np, pandas as pd
R = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{R}/CASP_presentation/01_문제정의_성적/scripts")
from proxy_lib import (read_casp_ligands, read_pdb_atoms, read_model_cif,
                       binding_site, kabsch, _skeleton)
SUB = f"{R}/targets/L01/binders/stage2_submit_final/L01/L011177LG077_1"
BIND = f"{R}/targets/L01/binders/L011177"
T = "L011177"

ref_ligs = read_casp_ligands(SUB)
ref_ca, ref_heavy = read_pdb_atoms(SUB)
# grade 3 을 받은 copy = 아연에서 먼 쪽(exosite). 두 copy 중 Zn 거리가 큰 것을 고른다.
import re
import os
zn = []
lines = open(SUB).read().splitlines()
st = [i for i, l in enumerate(lines) if l.startswith("LIGAND ")]
for k, s0 in enumerate(st):
    if lines[s0].split()[2].upper() != "ZN":
        continue
    blk = lines[s0:(st[k+1] if k+1 < len(st) else len(lines))]
    ci = next(i for i, l in enumerate(blk) if re.match(r"^\s*\d+\s+\d+\s+.*V2000\s*$", l))
    for l in blk[ci+1:ci+1+int(blk[ci][:3])]:
        zn.append([float(l[0:10]), float(l[10:20]), float(l[20:30])])
zn = np.array(zn)
dz = [float(np.linalg.norm(c - zn[0], axis=1).min()) for _, _, c in ref_ligs]
good = int(np.argmax(dz))
print(f"기준 copy = copy{good+1} (Zn 거리 {dz[good]:.1f} Å, 공식 grade 3 / 1.00 Å)")
code, els, crd = ref_ligs[good]
ref_mol = _skeleton(els, crd)
site = binding_site(ref_heavy, [crd])

pose = pd.read_csv("tables/S_pose_level.csv")
pose = pose[pose.target == T].set_index("cif")
rows, cache = [], {}
for cif in sorted(glob.glob(f"{BIND}/results/*/seed_*/sample_*/model.cif")):
    try: m_ca, _, m_ligs = read_model_cif(cif)
    except Exception: continue
    common = sorted(site & set(ref_ca) & set(m_ca))
    if len(common) < 3 or not m_ligs: continue
    U, tr = kabsch(np.array([m_ca[i] for i in common]), np.array([ref_ca[i] for i in common]))
    best = np.nan
    for e, c in [(e, (U @ c.T).T + tr) for _, e, c in m_ligs]:
        key = (len(e), tuple(e))
        if key not in cache:
            mm = _skeleton(e, c)
            cache[key] = (mm.GetSubstructMatches(ref_mol, uniquify=False, useChirality=False,
                                                 maxMatches=20000) if mm is not None else ())
        if not cache[key]: continue
        v = min(float(np.sqrt(((crd - c[list(mp)])**2).sum()/len(crd)))
                for mp in cache[key] if len(mp) == len(crd))
        best = v if np.isnan(best) else min(best, v)
    if np.isnan(best): continue
    r = pose.loc[cif] if cif in pose.index else None
    rows.append(dict(cif=cif, tool=cif.split("/results/")[1].split("/")[0],
                     seed=int(cif.split("/seed_")[1].split("/")[0]),
                     rmsd_vs_ours=round(best, 3),
                     our_rank=(None if r is None else r.our_rank),
                     ligand_iptm=(None if r is None else r.ligand_iptm)))
d = pd.DataFrame(rows)
d.to_csv("tables/S_L011177_selfref.csv", index=False)
hit = d[d.rmsd_vs_ours <= 2.5]
print(f"90개 중 우리 정답 copy와 2.5 Å 이내: {len(hit)}개 ({100*len(hit)/len(d):.1f}%)")
print("  도구별:", hit.tool.value_counts().to_dict())
print("  그 중 우리 순위 최상위:", int(hit.our_rank.min()), "| 우리 1등은",
      "적중" if float(d.loc[d.our_rank.idxmin(), "rmsd_vs_ours"]) <= 2.5 else "비적중",
      f"({d.loc[d.our_rank.idxmin(), 'rmsd_vs_ours']:.2f} Å)")
print("  전체 최선:", d.rmsd_vs_ours.min(), "Å")
