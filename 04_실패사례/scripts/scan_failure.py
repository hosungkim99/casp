#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
실패 51개 타겟에서 생성 포즈 90개 전부를 대리 정답과 비교하고,
2단계 선정 순위를 복원해 **생성이 못 만들었나, 선택이 못 골랐나** 를 가른다.

03 폴더의 scan_success.py 와 같은 절차를 실패 타겟에 적용한 것이다.
02 폴더는 1번 실패 38개만 다뤘고, 여기서는 2번 실패 12개와 판정불가 1개까지 전부 돌린다.

출력
  tables/F_pose_level.csv      (타겟 x 90포즈)
  tables/F_choice_summary.csv  (타겟별 요약)
"""
import sys, os, glob, csv
import numpy as np, pandas as pd

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{ROOT}/CASP_presentation/01_문제정의_성적/scripts")
from proxy_lib import (read_casp_ligands, read_pdb_atoms, read_model_cif,
                       binding_site, kabsch, _skeleton)

SRC  = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
RES  = f"{ROOT}/targets/L01/L01_results"
BIND = f"{ROOT}/targets/L01/binders"
T02  = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택/tables"
OUT  = f"{ROOT}/CASP_presentation/04_실패사례/tables"
OURS, SUCCESS = 77, 2.5

bk = pd.read_csv(f"{T02}/L01_buckets.csv").set_index("target")
want = [t for t in bk.index if bk.loc[t, "outcome"] == "실패"]
print(f"대상 {len(want)}개 (실패 타겟 전체)")

df = pd.read_csv(SRC); df = df[df.assessment.str.startswith("L01")].copy()
df["pose_grade"] = df.pose_grade.fillna(0.0)
sel = pd.read_csv(f"{BIND}/stage2_mc_selection_final.csv").set_index("binder")


def our_ranking(b):
    """stage2_select_multicopy.py 의 4키 정렬을 90개 구조 전부에 재현."""
    d = f"{BIND}/{b}/consensus_s2"
    pc, mem, mt = (f"{d}/02_pocket_candidates/pocket_candidates.csv",
                   f"{d}/02_pocket_candidates/members.csv",
                   f"{d}/00_collect/master_table.csv")
    if not all(os.path.exists(x) for x in (pc, mem, mt)):
        return None
    pockets = list(csv.DictReader(open(pc)))
    table = {r["cif"]: r for r in csv.DictReader(open(mt)) if r.get("cif")}
    by = {}
    for m in csv.DictReader(open(mem)):
        if m.get("cif"):
            by.setdefault(m["cif"], []).append(m["pocket_id"])
    if not by:
        return None
    N = max(len(v) for v in by.values())
    tops = {p["pocket_id"] for p in
            sorted(pockets, key=lambda p: int(p["size"]), reverse=True)[:N]}
    rows = []
    for cif, pl in by.items():
        tr = table.get(cif, {})
        try: lig = float(tr.get("ligand_iptm"))
        except (TypeError, ValueError): lig = 0.0
        rows.append(dict(cif=cif, coverage=len(set(pl) & tops),
                         n_in_top=sum(1 for p in pl if p in tops),
                         ligand_iptm=round(lig, 4),
                         has_clash=str(tr.get("has_clash")).lower() in ("true","1","yes")))
    rows.sort(key=lambda r: (not r["has_clash"], r["coverage"], r["n_in_top"],
                             r["ligand_iptm"]), reverse=True)
    for i, r in enumerate(rows, 1):
        r["our_rank"] = i
    sizes = {p["pocket_id"]: int(p["size"]) for p in pockets}
    return N, sizes, rows


def pick_proxy(t):
    d = df[(df.assessment == t) & (df.group_id != OURS)]
    agg = d.groupby("group_id").agg(g=("pose_grade","sum"), p=("lddt_pli","sum"),
            rb=("bisy_rmsd","min"), rw=("bisy_rmsd","max")).sort_values(["g","p"], ascending=False)
    return int(agg.index[0]), agg.iloc[0]


pose_rows, summ, skipped = [], [], []
for ti, t in enumerate(want, 1):
    rk = our_ranking(t)
    if rk is None:
        print(f"  [{ti}/{len(want)}] {t}: 선택 근거 없음"); skipped.append((t, "선택근거없음")); continue
    N, sizes, rrows = rk
    rank_of = {r["cif"]: r for r in rrows}

    pg, pinfo = pick_proxy(t)
    pl, pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l", f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
    if not (os.path.exists(pl) and os.path.exists(pt)):
        print(f"  [{ti}/{len(want)}] {t}: 대리정답 없음"); skipped.append((t, "대리정답없음")); continue
    ref_ligs = read_casp_ligands(pl)
    ref_ca, ref_heavy = read_pdb_atoms(pt)
    site = binding_site(ref_heavy, [c for _,_,c in ref_ligs])
    ref_mols = [_skeleton(e, c) for _, e, c in ref_ligs]

    cache, recs = {}, []
    for cif in sorted(glob.glob(f"{BIND}/{t}/results/*/seed_*/sample_*/model.cif")):
        try: m_ca, _, m_ligs = read_model_cif(cif)
        except Exception: continue
        common = sorted(site & set(ref_ca) & set(m_ca))
        if len(common) < 3 or not m_ligs: continue
        U, tr = kabsch(np.array([m_ca[i] for i in common]),
                       np.array([ref_ca[i] for i in common]))
        moved = [(e, (U @ c.T).T + tr) for _, e, c in m_ligs]
        M = np.full((len(ref_ligs), len(moved)), np.nan)
        for i, (_, er, cr) in enumerate(ref_ligs):
            for j, (em, cm) in enumerate(moved):
                key = (i, len(em), tuple(em))
                if key not in cache:
                    mm = _skeleton(em, cm)
                    cache[key] = (mm.GetSubstructMatches(ref_mols[i], uniquify=False,
                                  useChirality=False, maxMatches=20000)
                                  if (mm is not None and ref_mols[i] is not None) else ())
                if not cache[key]: continue
                M[i, j] = min(float(np.sqrt(((cr - cm[list(mp)])**2).sum()/len(cr)))
                              for mp in cache[key] if len(mp) == len(cr))
        if np.all(np.isnan(M)): continue
        per_ref = [np.nanmin(M[i]) if not np.all(np.isnan(M[i])) else np.nan
                   for i in range(len(ref_ligs))]
        r = rank_of.get(cif)
        recs.append(dict(target=t, tool=cif.split("/results/")[1].split("/")[0],
            seed=int(cif.split("/seed_")[1].split("/")[0]),
            sample=int(cif.split("/sample_")[1].split("/")[0]),
            rmsd_best_copy=round(float(np.nanmin(per_ref)), 3),
            rmsd_worst_copy=(round(float(np.nanmax(per_ref)), 3)
                             if not np.any(np.isnan(per_ref)) else None),
            our_rank=(r["our_rank"] if r else None),
            coverage=(r["coverage"] if r else None),
            ligand_iptm=(r["ligand_iptm"] if r else None), cif=cif))
    if not recs:
        print(f"  [{ti}/{len(want)}] {t}: 비교 실패"); skipped.append((t, "그래프매칭실패")); continue
    p = pd.DataFrame(recs); pose_rows.append(p)

    sub_cif = sel.loc[t, "cif"] if t in sel.index else None
    srow = p[p.cif == sub_cif]
    hit = p[p.rmsd_best_copy <= SUCCESS]
    best = p.loc[p.rmsd_best_copy.idxmin()]
    pp = p.dropna(subset=["our_rank"])
    dom = pp[pp.coverage >= 1]
    if len(dom) < 3: dom = pp
    off_us = df[(df.assessment == t) & (df.group_id == OURS)]
    summ.append(dict(target=t, ftype=str(bk.loc[t, "ftype"]), n_copies=N, n_poses=len(p),
        our_pick_rmsd=(round(float(srow.rmsd_best_copy.iloc[0]), 3) if len(srow) else None),
        our_pick_rank1_iptm=(round(float(srow.ligand_iptm.iloc[0]), 4) if len(srow) else None),
        best_rmsd=round(float(best.rmsd_best_copy), 3),
        best_pose_our_rank=(int(best.our_rank) if pd.notna(best.our_rank) else None),
        n_hit=len(hit), hit_rate=round(100*len(hit)/len(p), 1),
        hit_rate_in_pocket=round(100*float((dom.rmsd_best_copy <= SUCCESS).mean()), 1),
        hit_best_our_rank=(int(hit.our_rank.min()) if len(hit) and hit.our_rank.notna().any() else None),
        tool_best=str(best.tool), seed_best=int(best.seed),
        tools_hit=";".join(f"{k}:{v}" for k, v in hit.tool.value_counts().items()),
        dom_pocket_size=max(sizes.values()) if sizes else None, n_pockets=len(sizes),
        proxy_group=pg, proxy_rmsd_worst=round(float(pinfo.rw), 2),
        proxy_reliable=bool(pinfo.rw <= SUCCESS),
        teams_any=int(bk.loc[t, "teams_any"]),
        our_grade_best=(int(off_us.pose_grade.fillna(0).max()) if len(off_us) else None),
        submitted_rmsd_official=round(float(off_us.bisy_rmsd.min()), 2) if len(off_us) else None,
    ))
    s = summ[-1]
    print(f"  [{ti}/{len(want)}] {t}: 적중 {s['n_hit']}/90 ({s['hit_rate']}%) | "
          f"우리선택 {s['our_pick_rmsd']} / 최선 {s['best_rmsd']} / 공식 {s['submitted_rmsd_official']}")

pd.concat(pose_rows).to_csv(f"{OUT}/F_pose_level.csv", index=False)
pd.DataFrame(summ).to_csv(f"{OUT}/F_choice_summary.csv", index=False)
print(f"\n저장: {OUT}/F_pose_level.csv ({sum(len(x) for x in pose_rows)}행), F_choice_summary.csv ({len(summ)}행)")
if skipped:
    print("제외:", skipped)
