#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
사례별 상호작용 분석.

우리 제출 구조와 대리 정답을, **같은 좌표계로 겹친 뒤** 리간드 주변 접촉을 비교한다.

재는 것
  · 접촉 residue (리간드 중원자 4.0 A 이내) — 우리 / 대리 정답 / 공유
  · 극성 접촉 (N·O·F 끼리 3.5 A 이내) — 수소결합 후보
  · Zn 배위 (리간드 원자 ~ Zn 2.6 A 이내)
  · 공식 pocket_recall / interaction_recall 과 대조

⚠ 대리 정답은 1등 팀의 **예측 구조**다. 여기서 말하는 '정답 접촉'은 그 구조의 접촉이며
   실험 구조의 접촉이 아니다. 신뢰 구간(proxy_reliable) 타겟에서만 해석할 것.

출력 tables/S_interactions.csv, tables/S_contact_detail.csv
"""
import sys, os, re
import numpy as np, pandas as pd

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{ROOT}/CASP_presentation/01_문제정의_성적/scripts")
from proxy_lib import read_casp_ligands, binding_site, kabsch

SUB  = f"{ROOT}/targets/L01/binders/stage2_submit_final/L01"
RES  = f"{ROOT}/targets/L01/L01_results"
OUT  = f"{ROOT}/CASP_presentation/03_성공사례/tables"
T02  = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택/tables"
OFF  = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
POLAR = {"N", "O", "F"}
CUT_CONTACT, CUT_POLAR, CUT_ZN = 4.0, 3.5, 2.8


def read_protein(path):
    """PDB ATOM 레코드 → (ca, heavy, resname)."""
    ca, heavy, name = {}, [], {}
    for l in open(path):
        if not l.startswith("ATOM"):
            continue
        el = (l[76:78].strip() or l[12:16].strip()[0])
        if el == "H":
            continue
        rn = int(l[22:26])
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        heavy.append((rn, el, xyz))
        name[rn] = l[17:20].strip()
        if l[12:16].strip() == "CA":
            ca[rn] = xyz
    return ca, heavy, name


def read_cofactors(path):
    """CASP LG 포맷에서 ZN 등 보조분자 좌표."""
    lines = open(path).read().splitlines()
    starts = [i for i, l in enumerate(lines) if l.startswith("LIGAND ")]
    out = []
    for k, s in enumerate(starts):
        code = lines[s].split()[2] if len(lines[s].split()) > 2 else "?"
        if code.upper() != "ZN":
            continue
        end = starts[k+1] if k+1 < len(starts) else len(lines)
        blk = lines[s:end]
        ci = next((i for i, l in enumerate(blk)
                   if re.match(r"^\s*\d+\s+\d+\s+.*V2000\s*$", l)), None)
        if ci is None:
            continue
        n = int(blk[ci][:3])
        for l in blk[ci+1:ci+1+n]:
            out.append(np.array([float(l[0:10]), float(l[10:20]), float(l[20:30])]))
    return out


def contacts(ligs, heavy, name, cut):
    """리간드 중원자 cut 이내 residue 집합과, 극성 접촉 쌍."""
    L = np.vstack([c for _, _, c in ligs])
    LE = [e for _, els, _ in ligs for e in els]
    res, polar = set(), []
    for rn, el, xyz in heavy:
        d = np.linalg.norm(L - xyz, axis=1)
        if d.min() <= cut:
            res.add(rn)
        if el in POLAR:
            for i in np.where(d <= CUT_POLAR)[0]:
                if LE[i] in POLAR:
                    polar.append((rn, name.get(rn, "?"), el, LE[i], round(float(d[i]), 2)))
    return res, polar


off = pd.read_csv(OFF, dtype={"group_id": str})
off = off[(off.assessment.str.startswith("L01")) & (off.group_id == "077")]
s = pd.read_csv(f"{OUT}/S_choice_summary.csv").set_index("target")
bk = pd.read_csv(f"{T02}/L01_buckets.csv").set_index("target")

rows, detail = [], []
for t in s.index:
    pg = int(s.loc[t, "proxy_group"])
    ours = f"{SUB}/{t}LG077_1"
    pl, pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l", f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
    if not all(os.path.exists(x) for x in (ours, pl, pt)):
        continue

    o_ligs = read_casp_ligands(ours)
    o_ca, o_heavy, o_name = read_protein(ours)
    o_zn = read_cofactors(ours)
    r_ligs = read_casp_ligands(pl)
    r_ca, r_heavy, r_name = read_protein(pt)

    # 우리 구조를 대리 정답 프레임으로 (결합부위 CA 기준)
    site = binding_site([(rn, x) for rn, el, x in r_heavy], [c for _, _, c in r_ligs])
    common = sorted(site & set(o_ca) & set(r_ca))
    if len(common) < 3:
        continue
    U, tr = kabsch(np.array([o_ca[i] for i in common]), np.array([r_ca[i] for i in common]))
    mv = lambda X: (U @ np.atleast_2d(X).T).T + tr
    o_ligs_m = [(c, e, mv(x)) for c, e, x in o_ligs]
    o_heavy_m = [(rn, el, mv(x)[0]) for rn, el, x in o_heavy]
    o_zn_m = [mv(z)[0] for z in o_zn]

    o_res, o_pol = contacts(o_ligs_m, o_heavy_m, o_name, CUT_CONTACT)
    r_res, r_pol = contacts(r_ligs, [(rn, el, x) for rn, el, x in r_heavy], r_name, CUT_CONTACT)
    shared = o_res & r_res

    # Zn 배위 (우리 구조 안에서)
    zn_min = None
    if o_zn_m:
        L = np.vstack([c for _, _, c in o_ligs_m])
        zn_min = round(float(min(np.linalg.norm(L - z, axis=1).min() for z in o_zn_m)), 2)

    oo = off[off.assessment == t]
    rows.append(dict(target=t, n_copies=int(s.loc[t, "n_copies"]),
        proxy_group=pg, proxy_reliable=bool(s.loc[t, "proxy_reliable"]),
        our_contacts=len(o_res), ref_contacts=len(r_res), shared=len(shared),
        recall=round(len(shared)/len(r_res), 3) if r_res else None,
        precision=round(len(shared)/len(o_res), 3) if o_res else None,
        jaccard=round(len(shared)/len(o_res | r_res), 3) if (o_res | r_res) else None,
        our_polar=len(o_pol), ref_polar=len(r_pol),
        zn_min_dist=zn_min, zn_coordinated=(zn_min is not None and zn_min <= CUT_ZN),
        official_pocket_recall=round(float(oo.pocket_recall.max()), 3) if len(oo) else None,
        official_interaction_recall=round(float(oo.interaction_recall.max()), 3) if len(oo) else None,
        official_lddt_pli=round(float(oo.lddt_pli.max()), 3) if len(oo) else None,
        teams_any=int(bk.loc[t, "teams_any"]),
        our_res=";".join(f"{o_name.get(r,'?')}{r}" for r in sorted(o_res)),
        ref_res=";".join(f"{r_name.get(r,'?')}{r}" for r in sorted(r_res)),
        shared_res=";".join(f"{r_name.get(r,'?')}{r}" for r in sorted(shared))))
    for rn, nm, el, le, d in o_pol:
        detail.append(dict(target=t, who="우리", res=f"{nm}{rn}", prot_atom=el, lig_atom=le, dist=d))
    for rn, nm, el, le, d in r_pol:
        detail.append(dict(target=t, who="대리정답", res=f"{nm}{rn}", prot_atom=el, lig_atom=le, dist=d))
    print(f"  {t}: 접촉 우리 {len(o_res)} / 정답 {len(r_res)} / 공유 {len(shared)} "
          f"(recall {rows[-1]['recall']}, 공식 {rows[-1]['official_pocket_recall']})"
          + (f"  Zn {zn_min} A" if zn_min else ""))

pd.DataFrame(rows).to_csv(f"{OUT}/S_interactions.csv", index=False)
pd.DataFrame(detail).to_csv(f"{OUT}/S_contact_detail.csv", index=False)
print(f"\n저장: {OUT}/S_interactions.csv, S_contact_detail.csv")
