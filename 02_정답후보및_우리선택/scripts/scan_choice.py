#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
1번 실패(선택 실패) 타겟에서 **우리 선택의 내부**를 연다.

각 타겟의 생성 포즈 90개 전부에 대해
  (a) 대리정답과의 RMSD           = 그 포즈가 정답이었는가
  (b) 우리 파이프라인의 순위 근거 = coverage / n_in_top / ligand_iptm / pocket_id
를 같은 표에 놓고, 우리가 왜 그 포즈를 1등으로 올렸는지 본다.

순위 재현은 targets/L01/scripts/05_select/stage2_select_multicopy.py 와 동일한 4키 정렬.

출력
  tables/L01_pose_level.csv       (타겟 x 90포즈 전부)
  tables/L01_choice_summary.csv   (타겟별 요약)
"""
import sys, os, glob, csv, re
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "01_문제정의_성적", "scripts"))
from proxy_lib import (read_casp_ligands, read_pdb_atoms, read_model_cif,
                       binding_site, kabsch, graph_rmsd, _skeleton)

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
SRC  = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
RES  = f"{ROOT}/targets/L01/L01_results"
BIND = f"{ROOT}/targets/L01/binders"
T02  = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택/tables"
OURS, SUCCESS = 77, 2.5

bk = pd.read_csv(f"{T02}/L01_buckets.csv").set_index("target")
want = [t for t in bk.index if bk.loc[t,"ftype"] == "1번 실패"]
print(f"대상 {len(want)}개 (1번 실패 전체)")

df = pd.read_csv(SRC); df = df[df.assessment.str.startswith("L01")].copy()
df["pose_grade"] = df.pose_grade.fillna(0.0)
sel = pd.read_csv(f"{BIND}/stage2_mc_selection_final.csv").set_index("binder")


def our_ranking(b):
    """stage2_select_multicopy.py 의 4키 정렬을 90개 구조 전부에 대해 재현."""
    d = f"{BIND}/{b}/consensus_s2"
    pc = f"{d}/02_pocket_candidates/pocket_candidates.csv"
    mem = f"{d}/02_pocket_candidates/members.csv"
    mt = f"{d}/00_collect/master_table.csv"
    if not all(os.path.exists(x) for x in (pc, mem, mt)): return None
    pockets = list(csv.DictReader(open(pc)))
    table = {r["cif"]: r for r in csv.DictReader(open(mt)) if r.get("cif")}
    by = {}
    for m in csv.DictReader(open(mem)):
        if m.get("cif"): by.setdefault(m["cif"], []).append(m["pocket_id"])
    if not by: return None
    N = max(len(v) for v in by.values())
    topN = [p["pocket_id"] for p in sorted(pockets, key=lambda p: int(p["size"]),
                                           reverse=True)[:N]]
    tops = set(topN)
    rows = []
    for cif, pl in by.items():
        tr = table.get(cif, {})
        try: lig = float(tr.get("ligand_iptm"))
        except (TypeError, ValueError): lig = 0.0
        rows.append(dict(cif=cif, coverage=len(set(pl) & tops),
                         n_in_top=sum(1 for p in pl if p in tops),
                         ligand_iptm=round(lig, 4),
                         has_clash=str(tr.get("has_clash")).lower() in ("true","1","yes"),
                         pockets=";".join(sorted(pl))))
    rows.sort(key=lambda r: (not r["has_clash"], r["coverage"], r["n_in_top"],
                             r["ligand_iptm"]), reverse=True)
    for i, r in enumerate(rows, 1): r["our_rank"] = i
    sizes = {p["pocket_id"]: int(p["size"]) for p in pockets}
    return N, topN, sizes, rows


def pick_proxy(t):
    d = df[(df.assessment == t) & (df.group_id != OURS)]
    agg = d.groupby("group_id").agg(g=("pose_grade","sum"), p=("lddt_pli","sum"),
            rb=("bisy_rmsd","min"), rw=("bisy_rmsd","max")).sort_values(["g","p"], ascending=False)
    return int(agg.index[0]), agg.iloc[0]


pose_rows, summ = [], []
for ti, t in enumerate(want, 1):
    rk = our_ranking(t)
    if rk is None:
        print(f"  [{ti}/{len(want)}] {t}: 선택 근거 파일 없음"); continue
    N, topN, sizes, rrows = rk
    rank_of = {r["cif"]: r for r in rrows}

    pg, pinfo = pick_proxy(t)
    pl = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l"
    pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
    if not (os.path.exists(pl) and os.path.exists(pt)):
        print(f"  [{ti}/{len(want)}] {t}: 대리정답 없음"); continue
    ref_ligs = read_casp_ligands(pl)
    ref_ca, ref_heavy = read_pdb_atoms(pt)
    site = binding_site(ref_heavy, [c for _,_,c in ref_ligs])
    ref_mols = [_skeleton(e, c) for _, e, c in ref_ligs]

    cache = {}
    recs = []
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
                mats = cache[key]
                if not mats: continue
                v = min(float(np.sqrt(((cr - cm[list(mp)])**2).sum()/len(cr)))
                        for mp in mats if len(mp) == len(cr))
                M[i, j] = v
        if np.all(np.isnan(M)): continue
        per_ref = [np.nanmin(M[i]) if not np.all(np.isnan(M[i])) else np.nan
                   for i in range(len(ref_ligs))]
        r = rank_of.get(cif)
        tool = cif.split("/results/")[1].split("/")[0]
        seed = int(cif.split("/seed_")[1].split("/")[0])
        samp = int(cif.split("/sample_")[1].split("/")[0])
        recs.append(dict(target=t, tool=tool, seed=seed, sample=samp,
            rmsd_best_copy=round(float(np.nanmin(per_ref)), 3),
            rmsd_worst_copy=(round(float(np.nanmax(per_ref)), 3)
                             if not np.any(np.isnan(per_ref)) else None),
            our_rank=(r["our_rank"] if r else None),
            coverage=(r["coverage"] if r else None),
            n_in_top=(r["n_in_top"] if r else None),
            ligand_iptm=(r["ligand_iptm"] if r else None),
            pockets=(r["pockets"] if r else None), cif=cif))
    if not recs:
        print(f"  [{ti}/{len(want)}] {t}: 비교 실패"); continue
    p = pd.DataFrame(recs)
    pose_rows.append(p)

    sub_cif = sel.loc[t, "cif"] if t in sel.index else None
    srow = p[p.cif == sub_cif]
    hit = p[p.rmsd_best_copy <= SUCCESS]
    bestrow = p.loc[p.rmsd_best_copy.idxmin()]
    pp = p.dropna(subset=["our_rank"])
    summ.append(dict(target=t, n_copies=N, n_poses=len(p),
        dom_pocket_size=max(sizes.values()) if sizes else None,
        n_pockets=len(sizes),
        our_pick_rank1_rmsd=(round(float(srow.rmsd_best_copy.iloc[0]),3) if len(srow) else None),
        our_pick_iptm=(float(srow.ligand_iptm.iloc[0]) if len(srow) else None),
        best_rmsd=round(float(bestrow.rmsd_best_copy),3),
        best_pose_our_rank=(int(bestrow.our_rank) if pd.notna(bestrow.our_rank) else None),
        best_pose_iptm=(float(bestrow.ligand_iptm) if pd.notna(bestrow.ligand_iptm) else None),
        n_hit=len(hit),
        hit_best_our_rank=(int(hit.our_rank.min()) if len(hit) and hit.our_rank.notna().any() else None),
        hit_in_dom_pocket=(int((hit.coverage >= 1).sum()) if len(hit) else 0),
        spearman_iptm_rmsd=(round(float(pp[["ligand_iptm","rmsd_best_copy"]].corr(method="spearman").iloc[0,1]),3)
                            if len(pp) > 5 else None),
        proxy_reliable=bool(pinfo.rw <= SUCCESS), proxy_group=pg,
        teams_any=int(bk.loc[t,"teams_any"]),
        submitted_rmsd_official=round(float(df[(df.assessment==t)&(df.group_id==OURS)].bisy_rmsd.min()),2),
    ))
    s = summ[-1]
    print(f"  [{ti}/{len(want)}] {t}: 우리1등 {s['our_pick_rank1_rmsd']} A / "
          f"최선 {s['best_rmsd']} A (우리순위 {s['best_pose_our_rank']}) / "
          f"적중 {s['n_hit']}개, 그중 최고순위 {s['hit_best_our_rank']} / "
          f"rho(iptm,rmsd) {s['spearman_iptm_rmsd']}")

pd.concat(pose_rows).to_csv(f"{T02}/L01_pose_level.csv", index=False)
pd.DataFrame(summ).to_csv(f"{T02}/L01_choice_summary.csv", index=False)
print(f"\n저장: {T02}/L01_pose_level.csv, L01_choice_summary.csv")
