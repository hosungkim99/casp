#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
02 폴더용 분류 — 성공/실패 이분 + 실패를 1번(선택)/2번(생성)으로 쪼갠 뒤
커뮤니티 성적과 교차시켜 사용자가 지정한 버킷으로 나눈다.

정의
  타겟 성공 : 우리 제출본의 copy 중 하나라도 pose_grade >= 2  (= 주 결합자리를 맞힘)
  타겟 실패 : 어떤 copy도 grade >= 2 가 아님
  1번 실패  : 실패 + 90개 생성 포즈 중 대리정답 2.5 A 이내가 하나라도 있음 (선택 실패)
  2번 실패  : 실패 + 90개 전부 2.5 A 밖            (생성 실패)
  teams_any : 42팀 중 주 copy를 맞춘(grade>=2 하나 이상) 팀 수. 우리 포함.

출력 tables/L01_buckets.csv, tables/L01_team_rank_per_target.csv
"""
import pandas as pd, numpy as np
import os

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
SRC  = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
SMI  = f"{ROOT}/presentation/data_official/L01.smiles.stage2.csv"
C01  = f"{ROOT}/CASP_presentation/01_문제정의_성적/tables"
OUT  = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택/tables"
OURS = 77

df = pd.read_csv(SRC)
df = df[df.assessment.str.startswith("L01")].copy()
df["pose_grade"] = df.pose_grade.fillna(0.0)

smi = pd.read_csv(SMI)
smi.columns = ["target","lig_code","smiles","stoich","cof_code","cof_smiles","cof_stoich"]
stoich  = smi.set_index("target").stoich
ligcode = smi.set_index("target").lig_code
nheavy  = smi.set_index("target").smiles.map(
    lambda s: sum(1 for ch in str(s) if ch.isalpha() and ch.upper() not in ("H",)))

targets = sorted(df.assessment.unique())
groups  = sorted(df.group_id.unique())

rec = {}
for (t,g), sub in df.groupby(["assessment","group_id"]):
    gr = sorted(sub.pose_grade.tolist(), reverse=True)
    gr += [0.0]*(stoich[t]-len(gr))
    rec[(t,g)] = gr

scan = pd.read_csv(f"{C01}/L01_candidate_scan.csv").set_index("target")

rows, rankrows = [], []
for t in targets:
    n = stoich[t]
    per = {g: rec.get((t,g), [0.0]*n) for g in groups}
    teams_any = sum(1 for g in groups if max(per[g]) >= 2)
    teams_all = sum(1 for g in groups if min(per[g]) >= 2)
    # 타겟별 팀 랭킹 (공식 집계 = copy 평균 grade, 동률은 평균 등수)
    avg = pd.Series({g: sum(per[g])/n for g in groups})
    rk  = avg.rank(ascending=False, method="min")
    our = per[OURS]
    for g in groups:
        rankrows.append(dict(target=t, group_id=g, avg_grade=round(avg[g],3),
                             rank=int(rk[g]), ours=(g==OURS)))

    ok = max(our) >= 2
    if ok:
        outcome = "성공"
        ftype = "완전성공" if min(our) >= 2 else "부분성공"
    else:
        outcome = "실패"
        v = scan.loc[t,"verdict"] if t in scan.index else None
        ftype = {"선택 실패":"1번 실패","생성 실패":"2번 실패"}.get(v, "판정불가")

    o = df[(df.assessment==t)&(df.group_id==OURS)]
    s = scan.loc[t] if t in scan.index else None
    rows.append(dict(
        target=t, lig_code=ligcode[t], n_copies=n, heavy_atoms=nheavy[t],
        outcome=outcome, ftype=ftype,
        our_grades="/".join(f"{x:.0f}" for x in our),
        our_rank=int(rk[OURS]), our_avg_grade=round(sum(our)/n,3),
        our_rmsd_best=round(o.bisy_rmsd.min(),2) if len(o) else None,
        our_pli_best=round(o.lddt_pli.max(),3) if len(o) else None,
        our_pocket_best=round(o.pocket_recall.max(),2) if len(o) else None,
        teams_any=teams_any, teams_all=teams_all,
        cat01=pd.read_csv(f"{C01}/L01_case_classification.csv").set_index("target").loc[t,"cat"],
        gen_best_rmsd=(s.best_any_copy if s is not None else None),
        gen_n_hit=(s.n_poses_hit if s is not None else None),
        gen_hit_rate=(s.hit_rate if s is not None else None),
        proxy_reliable=(bool(s.proxy_reliable) if s is not None else None),
        proxy_group=(int(s.proxy_group) if s is not None else None),
        proxy_rmsd_worst=(s.proxy_rmsd_worst if s is not None else None),
    ))

t = pd.DataFrame(rows).set_index("target")

def bucket(r):
    if r.outcome == "성공":
        if r.teams_any == 1:            return "S-a 우리만 성공"
        if r.teams_any <= 6:            return "S-b 소수 팀만 성공"
        return "S-c 다수 팀 성공"
    tag = r.ftype[:5]
    if r.ftype == "판정불가":           return "X 판정불가"
    if r.teams_any == 0:                return f"{r.ftype[0]}-z 전 팀 실패"
    if r.teams_any >= 20:               return f"{r.ftype[0]}-a 우리만 실패"
    return f"{r.ftype[0]}-m 일부 팀 성공"

t["bucket"] = t.apply(bucket, axis=1)
t.to_csv(f"{OUT}/L01_buckets.csv")
pd.DataFrame(rankrows).to_csv(f"{OUT}/L01_team_rank_per_target.csv", index=False)

print("=== 성공/실패 ===")
print(t.outcome.value_counts().to_string())
print("\n=== 세부 ===")
print(t.ftype.value_counts().to_string())
print("\n=== 버킷 ===")
print(t.bucket.value_counts().sort_index().to_string())
print("\n=== 버킷 x copy 수 ===")
print(pd.crosstab(t.bucket, t.n_copies).to_string())
print("\n=== 우리 타겟별 순위 분포 (42팀 중) ===")
print(t.our_rank.describe()[["min","25%","50%","75%","max"]].to_string())
print("1위 타겟 수:", (t.our_rank==1).sum(), "| 상위 5위 이내:", (t.our_rank<=5).sum(),
      "| 하위 절반(22위 이하):", (t.our_rank>=22).sum())
print("\n=== 1번 실패 목록 ===")
print(t[t.ftype=="1번 실패"][["lig_code","n_copies","our_grades","our_rmsd_best",
      "gen_best_rmsd","gen_n_hit","teams_any","our_rank","proxy_reliable"]].sort_values(
      "teams_any", ascending=False).to_string())
print("\n=== 2번 실패 목록 ===")
print(t[t.ftype=="2번 실패"][["lig_code","n_copies","our_grades","our_rmsd_best",
      "gen_best_rmsd","teams_any","our_rank","proxy_reliable"]].sort_values(
      "teams_any", ascending=False).to_string())
print("\n저장:", OUT)
