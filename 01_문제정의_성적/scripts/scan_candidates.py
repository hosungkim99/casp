#!/usr/bin/env python
"""
실패 타겟에서 **우리가 생성한 포즈 전부**(도구 3종 x 시드 6 x 샘플 5 = 90개)를
대리 정답과 비교해, 실패의 성격을 가른다.

  선택 실패 : 올바른 포즈를 생성은 했는데 제출본으로 고르지 못함
  생성 실패 : 90개 어디에도 올바른 포즈가 없었음

대리 정답 = 그 타겟에서 가장 좋은 점수를 받은 팀의 제출 구조.
방법 검증은 validate_proxy.py 참고 (신뢰 구간에서 r=0.997, 차이 중앙값 -0.09 A).

사용: python scan_candidates.py [카테고리...]      예) python scan_candidates.py F1 F2 F3 S2
출력: tables/L01_candidate_scan.csv
"""
import sys, os, glob
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proxy_lib import (read_casp_ligands, read_pdb_atoms, read_model_cif,
                       binding_site, kabsch, graph_rmsd, _skeleton)

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
SRC = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
RES = f"{ROOT}/targets/L01/L01_results"
BIND = f"{ROOT}/targets/L01/binders"
OUT = f"{ROOT}/CASP_presentation/01_문제정의_성적"
OURS = 77
SUCCESS = 2.5           # 공식 성공선 (A)

cats = sys.argv[1:] or ["F1", "F2", "F3", "S2"]
cls = pd.read_csv(f"{OUT}/tables/L01_case_classification.csv").set_index("target")
targets = [t for t in cls.index if cls.loc[t, "cat"] in cats]
print(f"대상 {len(targets)}개 타겟 (카테고리 {cats})")

df = pd.read_csv(SRC)
df = df[df.assessment.str.startswith("L01")].copy()
df["pose_grade"] = df.pose_grade.fillna(0.0)


def pick_proxy(t):
    d = df[(df.assessment == t) & (df.group_id != OURS)]
    agg = d.groupby("group_id").agg(g=("pose_grade", "sum"), p=("lddt_pli", "sum"),
                                    rb=("bisy_rmsd", "min"), rw=("bisy_rmsd", "max")
                                    ).sort_values(["g", "p"], ascending=False)
    return int(agg.index[0]), agg.iloc[0]


rows = []
for ti, t in enumerate(targets, 1):
    pg, pinfo = pick_proxy(t)
    pl = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l"
    pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
    if not (os.path.exists(pl) and os.path.exists(pt)):
        print(f"  [{ti}/{len(targets)}] {t}: 대리 정답 파일 없음"); continue

    ref_ligs = read_casp_ligands(pl)
    ref_ca, ref_heavy = read_pdb_atoms(pt)
    site = binding_site(ref_heavy, [c for _, _, c in ref_ligs])
    ref_mols = [_skeleton(e, c) for _, e, c in ref_ligs]

    cifs = sorted(glob.glob(f"{BIND}/{t}/results/*/seed_*/sample_*/model.cif"))
    if not cifs:
        print(f"  [{ti}/{len(targets)}] {t}: 생성 구조 없음"); continue

    match_cache = {}     # (ref_i, n_atoms, elements) -> 매칭 리스트
    best = []            # (rmsd_min_over_refcopies, rmsd_allcopies, path)
    for cif in cifs:
        try:
            m_ca, _, m_ligs = read_model_cif(cif)
        except Exception:
            continue
        common = sorted(site & set(ref_ca) & set(m_ca))
        if len(common) < 3 or not m_ligs:
            continue
        U, tr = kabsch(np.array([m_ca[i] for i in common]),
                       np.array([ref_ca[i] for i in common]))
        moved = [(e, (U @ c.T).T + tr) for _, e, c in m_ligs]

        M = np.full((len(ref_ligs), len(moved)), np.nan)
        for i, (_, er, cr) in enumerate(ref_ligs):
            for j, (em, cm) in enumerate(moved):
                key = (i, len(em), tuple(em))
                if key not in match_cache:
                    mm = _skeleton(em, cm)
                    match_cache[key] = (
                        mm.GetSubstructMatches(ref_mols[i], uniquify=False,
                                               useChirality=False, maxMatches=20000)
                        if (mm is not None and ref_mols[i] is not None) else ())
                mats = match_cache[key]
                if not mats:
                    continue
                v = min(float(np.sqrt(((cr - cm[list(mp)]) ** 2).sum() / len(cr)))
                        for mp in mats if len(mp) == len(cr))
                M[i, j] = v
        if np.all(np.isnan(M)):
            continue
        per_ref = [np.nanmin(M[i]) if not np.all(np.isnan(M[i])) else np.nan
                   for i in range(len(ref_ligs))]
        best.append((float(np.nanmin(per_ref)),
                     float(np.nanmax(per_ref)) if not np.any(np.isnan(per_ref)) else np.nan,
                     cif))

    if not best:
        print(f"  [{ti}/{len(targets)}] {t}: 비교 실패"); continue

    best.sort(key=lambda x: x[0])
    b_any, _, p_any = best[0]
    all_ok = [x for x in best if not np.isnan(x[1])]
    all_ok.sort(key=lambda x: x[1])
    b_all, p_all = (all_ok[0][1], all_ok[0][2]) if all_ok else (np.nan, "")

    n_hit = sum(1 for x in best if x[0] <= SUCCESS)
    tool = p_any.split("/results/")[1].split("/")[0]
    seed = p_any.split("/seed_")[1].split("/")[0]

    off = df[(df.assessment == t) & (df.group_id == OURS)]
    rows.append(dict(
        target=t, cat=cls.loc[t, "cat"], n_copies=len(ref_ligs),
        proxy_group=pg, proxy_rmsd_best=round(pinfo.rb, 2),
        proxy_rmsd_worst=round(pinfo.rw, 2), proxy_reliable=bool(pinfo.rw <= SUCCESS),
        n_poses=len(best),
        best_any_copy=round(b_any, 2),
        best_all_copies=round(b_all, 2) if not np.isnan(b_all) else None,
        n_poses_hit=n_hit, hit_rate=round(100 * n_hit / len(best), 1),
        best_tool=tool, best_seed=seed,
        submitted_rmsd_official=round(off.bisy_rmsd.min(), 2) if len(off) else None,
        verdict="선택 실패" if b_any <= SUCCESS else "생성 실패",
    ))
    print(f"  [{ti}/{len(targets)}] {t} {cls.loc[t,'cat']}: "
          f"{len(best)}개 포즈, 최선 {b_any:.2f} A ({tool} seed{seed}), "
          f"2.5A 이내 {n_hit}개 -> {rows[-1]['verdict']}")

r = pd.DataFrame(rows)
r.to_csv(f"{OUT}/tables/L01_candidate_scan.csv", index=False)
print(f"\n저장: tables/L01_candidate_scan.csv  ({len(r)}개 타겟)")
