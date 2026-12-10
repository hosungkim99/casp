#!/usr/bin/env python
"""
대리 정답 방식의 **검증**.

CASP17은 정답 구조를 공개하지 않아, 각 타겟의 1등 팀 제출 구조를 대리 정답으로 쓴다.
이 방식이 믿을 만한지 확인하려면, 공식 BiSyRMSD 를 아는 포즈로 대조해 보면 된다.

  우리가 실제 제출한 포즈 → 대리 정답과의 RMSD  (여기서 계산)
  우리가 실제 제출한 포즈 → 진짜 정답과의 RMSD  (CASP 공식 bisy_rmsd)

두 값이 비슷하면 대리 정답 방식이 성립한다.
차이의 크기 = 이 방법의 오차 한계이며, 이후 분석의 문턱값을 정하는 근거가 된다.

출력: tables/proxy_validation.csv
"""
import sys, os, glob
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proxy_lib import (read_casp_ligands, read_pdb_atoms, binding_site, pose_rmsd)

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
SRC = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
RES = f"{ROOT}/targets/L01/L01_results"
OUT = f"{ROOT}/CASP_presentation/01_문제정의_성적"
OURS = 77
OUR_DIR = f"{RES}/L01LG634"        # 우리 제출물이 들어 있는 디렉토리 (파일명은 LG077)

df = pd.read_csv(SRC)
df = df[df.assessment.str.startswith("L01")].copy()
df["pose_grade"] = df.pose_grade.fillna(0.0)
targets = sorted(df.assessment.unique())


def pick_proxy(t, exclude=OURS):
    """타겟 t 의 대리 정답 팀: grade 합이 최대, 동점이면 lDDT-PLI 합이 최대."""
    d = df[(df.assessment == t) & (df.group_id != exclude)]
    if d.empty:
        return None
    agg = d.groupby("group_id").agg(g=("pose_grade", "sum"),
                                    p=("lddt_pli", "sum"),
                                    r_best=("bisy_rmsd", "min"),
                                    r_worst=("bisy_rmsd", "max")).sort_values(
        ["g", "p"], ascending=False)
    return agg.index[0], agg.iloc[0]


def paths(group, t):
    lg = f"{RES}/L01LG{group:03d}/{t}LG{group:03d}_1"
    return lg + "_l", lg + "_t"


rows = []
for t in targets:
    pick = pick_proxy(t)
    if pick is None:
        continue
    pg, pinfo = pick
    pl, pt = paths(pg, t)
    ol, ot = f"{OUR_DIR}/{t}LG077_1_l", f"{OUR_DIR}/{t}LG077_1_t"
    if not all(os.path.exists(x) for x in (pl, pt, ol, ot)):
        rows.append(dict(target=t, proxy_group=pg, note="파일 없음"))
        continue
    try:
        ref_ligs = read_casp_ligands(pl)
        ref_ca, ref_heavy = read_pdb_atoms(pt)
        our_ligs = read_casp_ligands(ol)
        our_ca, _ = read_pdb_atoms(ot)
        site = binding_site(ref_heavy, [c for _, _, c in ref_ligs])
        rmsd, per_copy, nca = pose_rmsd(ref_ca, ref_ligs, our_ca, our_ligs, site)
    except Exception as e:
        rows.append(dict(target=t, proxy_group=pg, note=f"오류 {type(e).__name__}"))
        continue

    off = df[(df.assessment == t) & (df.group_id == OURS)]
    pc = [x for x in per_copy if x is not None]
    rows.append(dict(
        target=t, n_copies=len(ref_ligs),
        proxy_group=pg, proxy_grade=pinfo.g,
        proxy_rmsd_best=round(pinfo.r_best, 2),
        proxy_rmsd_worst=round(pinfo.r_worst, 2),
        site_residues=len(site), n_ca=nca,
        # 공식 bisy_rmsd 와 같은 기준으로 맞춘다: copy 단위 최선 / 최악
        rmsd_vs_proxy_best=round(min(pc), 3) if pc else None,
        rmsd_vs_proxy_worst=round(max(pc), 3) if pc else None,
        rmsd_vs_proxy_mean=round(rmsd, 3) if rmsd is not None else None,
        our_rmsd_best_official=round(off.bisy_rmsd.min(), 3) if len(off) else None,
        our_rmsd_worst_official=round(off.bisy_rmsd.max(), 3) if len(off) else None,
        our_grade=off.pose_grade.max() if len(off) else None,
        note="",
    ))

v = pd.DataFrame(rows)
v.to_csv(f"{OUT}/tables/proxy_validation.csv", index=False)

ok = v[v.rmsd_vs_proxy_best.notna() & v.our_rmsd_best_official.notna()].copy()
ok["diff"] = ok.rmsd_vs_proxy_best - ok.our_rmsd_best_official

print(f"타겟 {len(v)}개 중 계산 성공 {len(ok)}개, 실패 {len(v)-len(ok)}개")
if (v.note != "").any():
    print("실패 사유:", v[v.note != ""].note.value_counts().to_dict())

print("\n=== 대리 정답 품질 (1등 팀의 공식 BiSyRMSD) ===")
print(f"  최선 copy 기준: 중앙값 {v.proxy_rmsd_best.median():.2f} A, "
      f"<=2.5 A 인 타겟 {(v.proxy_rmsd_best <= 2.5).sum()}/{len(v)}")
print(f"  1등 팀도 grade 0 인 타겟(= 대리 정답 믿을 수 없음): {(v.proxy_grade == 0).sum()}개")

print("\n=== 검증: 우리 제출 포즈, copy 단위 최선끼리 비교 ===")
print(f"  차이(대리-공식): 중앙값 {ok['diff'].median():+.2f} A, "
      f"평균 {ok['diff'].mean():+.2f} A, 표준편차 {ok['diff'].std():.2f}")
print(f"  상관계수 r = {ok.rmsd_vs_proxy_best.corr(ok.our_rmsd_best_official):.3f}")

good = ok[ok.proxy_grade >= 2]
print(f"\n  대리 정답이 믿을 만한 타겟만 (1등 팀 grade>=2, {len(good)}개):")
print(f"    차이: 중앙값 {good['diff'].median():+.2f} A, 평균 {good['diff'].mean():+.2f} A, "
      f"표준편차 {good['diff'].std():.2f}")
print(f"    상관계수 r = {good.rmsd_vs_proxy_best.corr(good.our_rmsd_best_official):.3f}")
for lim in (1, 2, 3):
    print(f"    |차이| <= {lim} A 인 타겟: {(good['diff'].abs() <= lim).sum()}/{len(good)}")

print("\n=== 성공 판정이 일치하는가 (2.5 A 기준) ===")
a = good.our_rmsd_best_official <= 2.5
b = good.rmsd_vs_proxy_best <= 2.5
print(f"    공식 성공 & 대리 성공 : {(a & b).sum()}")
print(f"    공식 성공 & 대리 실패 : {(a & ~b).sum()}")
print(f"    공식 실패 & 대리 성공 : {(~a & b).sum()}")
print(f"    공식 실패 & 대리 실패 : {(~a & ~b).sum()}")
print(f"    일치율 {100*((a&b)|(~a&~b)).mean():.0f}%")

print("\n=== 차이가 큰 타겟 상위 8개 ===")
print(good.reindex(good['diff'].abs().sort_values(ascending=False).index)
      [["target", "n_copies", "proxy_group", "proxy_rmsd_best",
        "rmsd_vs_proxy_best", "our_rmsd_best_official", "diff"]].head(8).to_string(index=False))
print(f"\n저장: tables/proxy_validation.csv")
