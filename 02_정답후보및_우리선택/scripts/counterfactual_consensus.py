#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
반사실(counterfactual): "합의 포켓 안에서 **배향까지 합의**로 골랐다면 어땠을까".

우리 2단계 선정은 합의 포켓까지만 보고, 그 안에서는 ligand_iptm 하나로 1등을 정했다.
1단계 파이프라인에는 배향 클러스터링(SC-RMSD 2.0 A, 대표=medoid)이 있었지만
2단계에서는 우회했다. 그 단계를 되살렸다면 무엇을 골랐을지 측정한다.

절차
  1) 각 타겟 90개 구조를 대리정답 결합부위 CA 로 공통 프레임에 중첩
  2) 리간드 중원자 쌍별 RMSD (원소 기준 Hungarian 대응 — 분자 대칭 자동 처리)
  3) 2.0 A 임계로 greedy 클러스터링 → 최대 클러스터 → medoid
  4) 그 medoid 의 대리정답 RMSD 를 우리 실제 선택과 비교

출력 tables/L01_consensus_counterfactual.csv
"""
import sys, os, glob
import numpy as np, pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "01_문제정의_성적", "scripts"))
from proxy_lib import (read_casp_ligands, read_pdb_atoms, read_model_cif,
                       binding_site, kabsch, hungarian_rmsd)

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
RES  = f"{ROOT}/targets/L01/L01_results"
BIND = f"{ROOT}/targets/L01/binders"
T02  = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택/tables"
THR  = 2.0      # 1단계 파이프라인과 동일한 SC-RMSD 임계

pose = pd.read_csv(f"{T02}/L01_pose_level.csv")
summ = pd.read_csv(f"{T02}/L01_choice_summary.csv").set_index("target")
bk   = pd.read_csv(f"{T02}/L01_buckets.csv").set_index("target")
want = [t for t in summ.index
        if bool(summ.loc[t, "proxy_reliable"]) and int(bk.loc[t, "n_copies"]) == 1]
print(f"대상 {len(want)}개 (1번 실패 중 대리정답 신뢰 + 1 copy)")

rows = []
for t in want:
    pg = int(summ.loc[t, "proxy_group"])
    pl, pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l", f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
    ref_ligs = read_casp_ligands(pl)
    ref_ca, ref_heavy = read_pdb_atoms(pt)
    site = binding_site(ref_heavy, [c for _, _, c in ref_ligs])

    P = pose[pose.target == t].set_index("cif")
    items = []
    for cif in sorted(glob.glob(f"{BIND}/{t}/results/*/seed_*/sample_*/model.cif")):
        if cif not in P.index: continue
        try: m_ca, _, m_ligs = read_model_cif(cif)
        except Exception: continue
        common = sorted(site & set(ref_ca) & set(m_ca))
        if len(common) < 3 or not m_ligs: continue
        U, tr = kabsch(np.array([m_ca[i] for i in common]),
                       np.array([ref_ca[i] for i in common]))
        _, e, c = m_ligs[0]
        items.append((cif, e, (U @ c.T).T + tr))
    n = len(items)
    if n < 5:
        print(f"  {t}: 구조 부족({n})"); continue

    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = hungarian_rmsd(items[i][1], items[i][2],
                                               items[j][1], items[j][2])
    # greedy 클러스터링: 이웃 많은 것부터 씨앗
    unassigned, clusters = set(range(n)), []
    while unassigned:
        cnt = {i: int(((D[i, list(unassigned)] <= THR)).sum()) for i in unassigned}
        seed = max(cnt, key=cnt.get)
        mem = [j for j in unassigned if D[seed, j] <= THR]
        clusters.append(mem)
        unassigned -= set(mem)
    clusters.sort(key=len, reverse=True)
    big = clusters[0]
    sub = D[np.ix_(big, big)]
    medoid = big[int(np.argmin(sub.sum(axis=1)))]

    rmsds = np.array([P.loc[items[i][0], "rmsd_best_copy"] for i in range(n)])
    oracle_i = int(np.argmin(rmsds))
    oracle_cl = next((k for k, m in enumerate(clusters) if oracle_i in m), None)
    ranks = np.array([P.loc[items[i][0], "our_rank"] for i in range(n)])
    oi = int(np.nanargmin(ranks))
    ours = items[oi][0]
    # 우리 1등 포즈가 속한 클러스터
    our_cl = next((k for k, m in enumerate(clusters) if oi in m), None)
    rows.append(dict(
        target=t, n_poses=n, n_clusters=len(clusters),
        biggest_cluster=len(big), biggest_frac=round(100*len(big)/n, 1),
        consensus_medoid_rmsd=round(float(rmsds[medoid]), 2),
        consensus_medoid_our_rank=(int(ranks[medoid]) if not np.isnan(ranks[medoid]) else None),
        cluster_mean_rmsd=round(float(rmsds[big].mean()), 2),
        our_pick_rmsd=round(float(P.loc[ours, "rmsd_best_copy"]), 2),
        our_pick_cluster_rank=(our_cl + 1 if our_cl is not None else None),
        our_pick_cluster_size=(len(clusters[our_cl]) if our_cl is not None else None),
        oracle_rmsd=round(float(rmsds.min()), 2),
        random_hit_frac=round(100*float((rmsds <= 2.5).mean()), 1),
        oracle_cluster_rank=(oracle_cl + 1 if oracle_cl is not None else None),
        oracle_cluster_size=(len(clusters[oracle_cl]) if oracle_cl is not None else None),
        hit_in_biggest=int((rmsds[big] <= 2.5).sum()),
        biggest_hit_frac=round(100*float((rmsds[big] <= 2.5).mean()), 1),
        teams_any=int(bk.loc[t, "teams_any"]),
    ))
    r = rows[-1]
    print(f"  {t}: 클러스터 {len(clusters)}개, 최대 {len(big)}/{n} ({r['biggest_frac']}%) "
          f"-> medoid {r['consensus_medoid_rmsd']} A (우리순위 {r['consensus_medoid_our_rank']})  "
          f"vs 우리선택 {r['our_pick_rmsd']} A (클러스터 {r['our_pick_cluster_rank']}위, 크기 {r['our_pick_cluster_size']})"
          f"  vs 오라클 {r['oracle_rmsd']} A")

d = pd.DataFrame(rows)
d.to_csv(f"{T02}/L01_consensus_counterfactual.csv", index=False)
print("\n=== 요약 (2.5 A 이내 적중) ===")
print(f"  우리 실제 선택 (ligand_iptm) : {int((d.our_pick_rmsd<=2.5).sum())}/{len(d)}  중앙값 {d.our_pick_rmsd.median():.2f} A")
print(f"  배향 합의 medoid            : {int((d.consensus_medoid_rmsd<=2.5).sum())}/{len(d)}  중앙값 {d.consensus_medoid_rmsd.median():.2f} A")
print(f"  무작위 기대 적중률           : {d.random_hit_frac.mean():.1f}%  (= 기대 {len(d)*d.random_hit_frac.mean()/100:.1f}/{len(d)})")
print(f"  오라클                      : {int((d.oracle_rmsd<=2.5).sum())}/{len(d)}  중앙값 {d.oracle_rmsd.median():.2f} A")
print(f"\n우리 1등이 최대 클러스터에 속한 타겟: {int((d.our_pick_cluster_rank==1).sum())}/{len(d)}")
print(f"오라클 포즈가 최대 클러스터에 속한 타겟: {int((d.oracle_cluster_rank==1).sum())}/{len(d)}")
print("최대 클러스터 안에서 2.5 A 이내 비율(%):", d.biggest_hit_frac.tolist())
print(f"우리 1등이 속한 클러스터 크기 중앙값: {d.our_pick_cluster_size.median():.0f} (최대 클러스터 중앙값 {d.biggest_cluster.median():.0f})")
print(f"\n저장: {T02}/L01_consensus_counterfactual.csv")
