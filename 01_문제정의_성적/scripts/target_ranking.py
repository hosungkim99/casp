#!/usr/bin/env python
"""
L01 80개 타겟을 "전체 42팀 평균 pose grade"로 랭킹한다.

목적: 어떤 타겟이 모두에게 쉬웠는지 / 모두에게 어려웠는지를 먼저 보고,
      그 위에 우리 팀(077) 성적을 겹쳐 성공·실패 사례 후보를 고른다.

집계식은 공식 리더보드와 동일하다 (scripts/make_leaderboard.py 에서 검증됨):
    타겟 점수 S_g(T) = (copy별 grade 합) / (공식 copy 수 n_T),  미제출 copy = 0
    타겟 평균        = 42개 그룹에 대한 S_g(T) 의 산술평균, 미제출 그룹 = 0

출력
  tables/L01_target_ranking.csv
  tables/L01_target_ranking.md
"""
import pandas as pd
import os

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
SRC = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
SMI = f"{ROOT}/presentation/data_official/L01.smiles.stage2.csv"
OUT = f"{ROOT}/CASP_presentation/01_문제정의_성적"
OURS = 77  # 2단계 제출 그룹 코드 (1단계는 634)

# ---------------------------------------------------------------- 공식 점수
df = pd.read_csv(SRC)
df = df[df.assessment.str.startswith("L01")].copy()
df["pose_grade"] = df.pose_grade.fillna(0.0)   # NaN = 포켓 접촉 전무 -> 0점 (공식값과 일치)

groups = sorted(df.group_id.unique())
targets = sorted(df.assessment.unique())
print(f"L01 타겟 {len(targets)}개 / 그룹 {len(groups)}개")

# ---------------------------------------------------------------- 공식 copy 수
smi = pd.read_csv(SMI)
smi.columns = ["target", "lig_code", "smiles", "stoich",
               "cof_code", "cof_smiles", "cof_stoich"]
stoich = smi.set_index("target").stoich
ligcode = smi.set_index("target").lig_code
smiles = smi.set_index("target").smiles

# 교차 검증: CSV 행 수로 센 copy 수 == 공식 stoichiometry 여야 한다
rows_max = df.groupby(["assessment", "group_id"]).size().groupby("assessment").max()
mismatch = [t for t in targets if rows_max[t] != stoich[t]]
assert not mismatch, f"copy 수 불일치: {mismatch}"
print("copy 수: 공식 stoichiometry와 전부 일치")

# ---------------------------------------------------------------- 타겟 x 그룹 점수
g = df.groupby(["assessment", "group_id"]).agg(
    grade_sum=("pose_grade", "sum"),
    pli_sum=("lddt_pli", "sum"),
    rmsd_best=("bisy_rmsd", "min"),
).reset_index()
g["n_T"] = g.assessment.map(stoich)
g["grade"] = g.grade_sum / g.n_T
g["pli"] = g.pli_sum / g.n_T

# 42x80 전체 격자로 펼치고 미제출은 0점
grid = g.pivot(index="assessment", columns="group_id", values="grade").reindex(
    index=targets, columns=groups)
submitted = grid.notna()
grid0 = grid.fillna(0.0)

pli_grid = g.pivot(index="assessment", columns="group_id", values="pli").reindex(
    index=targets, columns=groups).fillna(0.0)
rmsd_grid = g.pivot(index="assessment", columns="group_id", values="rmsd_best").reindex(
    index=targets, columns=groups)

# ---------------------------------------------------------------- 타겟별 집계
t = pd.DataFrame(index=targets)
t.index.name = "target"
t["lig_code"] = [ligcode[x] for x in targets]
t["n_copies"] = [stoich[x] for x in targets]
t["n_groups"] = submitted.sum(axis=1)

t["mean_grade"] = grid0.mean(axis=1)            # 42팀 평균 (미제출 0) <- 랭킹 기준
t["mean_grade_sub"] = grid.mean(axis=1)         # 제출 팀만 평균 (참고용)
t["max_grade"] = grid0.max(axis=1)
t["pct_grade3"] = (grid0 >= 3.0).mean(axis=1) * 100     # 만점 달성 팀 비율
t["pct_grade_ge2"] = (grid0 >= 2.0).mean(axis=1) * 100  # "성공" 팀 비율
t["n_grade0"] = (grid0 == 0.0).sum(axis=1)

# 우리 팀
t["our_grade"] = grid0[OURS]
t["our_submitted"] = submitted[OURS]
t["our_pli"] = pli_grid[OURS]
t["our_rmsd_best"] = rmsd_grid[OURS]
# 우리 순위 (동점은 평균 순위, 높은 grade가 1위)
t["our_rank"] = grid0.rank(axis=1, ascending=False, method="min")[OURS].astype(int)
t["delta"] = t.our_grade - t.mean_grade          # 상대 성적: +면 평균보다 잘함

# ---------------------------------------------------------------- 랭킹
t = t.sort_values("mean_grade", ascending=False)
t.insert(0, "rank", range(1, len(t) + 1))

t.to_csv(f"{OUT}/tables/L01_target_ranking.csv", float_format="%.4f")

# ---------------------------------------------------------------- Markdown
hdr = ("| 순위 | 타겟 | 리간드 코드 | copy | 42팀 평균 grade | grade≥2 팀 % | "
       "최고 grade | 우리 grade | 우리 순위 | 평균과의 차 | 우리 lDDT-PLI | 우리 최소 RMSD |")
sep = "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
lines = [
    "# L01 타겟 랭킹 — 전체 42팀 평균 pose grade 기준",
    "",
    "순위 1 = **전체 팀이 가장 잘 푼 타겟**(쉬움), 순위 80 = 가장 못 푼 타겟(어려움).",
    "`평균과의 차` = 우리 grade − 42팀 평균. 양수면 평균보다 잘한 타겟.",
    "",
    f"집계식은 공식 리더보드와 동일(미제출 = 0점). 출처: `ligand_all_pose_scores.csv`",
    "",
    hdr, sep,
]
for tgt, r in t.iterrows():
    lines.append(
        f"| {r['rank']} | {tgt} | {r.lig_code} | {r.n_copies} | "
        f"**{r.mean_grade:.3f}** | {r.pct_grade_ge2:.1f} | {r.max_grade:.2f} | "
        f"**{r.our_grade:.2f}** | {r.our_rank} | {r.delta:+.3f} | "
        f"{r.our_pli:.3f} | {r.our_rmsd_best:.2f} |"
    )
open(f"{OUT}/tables/L01_target_ranking.md", "w").write("\n".join(lines) + "\n")

# ---------------------------------------------------------------- 요약 출력
print("\n=== 가장 쉬웠던 타겟 10개 ===")
print(t.head(10)[["lig_code", "n_copies", "mean_grade", "pct_grade_ge2",
                  "our_grade", "delta"]].round(3).to_string())
print("\n=== 가장 어려웠던 타겟 10개 ===")
print(t.tail(10)[["lig_code", "n_copies", "mean_grade", "pct_grade_ge2",
                  "our_grade", "delta"]].round(3).to_string())

print("\n=== 분포 ===")
print(f"42팀 평균 grade: 최고 {t.mean_grade.max():.3f} / 중앙 {t.mean_grade.median():.3f} "
      f"/ 최저 {t.mean_grade.min():.3f}")
print(f"우리 grade 분포: " + ", ".join(
    f"{k}={v}" for k, v in t.our_grade.round(2).value_counts().sort_index().items()))
print(f"우리가 제출하지 않은 타겟: {(~t.our_submitted).sum()}개")
print(f"아무도 grade>=2 를 못 받은 타겟: {(t.pct_grade_ge2 == 0).sum()}개")
print(f"우리가 평균 이상: {(t.delta > 0).sum()}개 / 평균 이하: {(t.delta < 0).sum()}개")

print("\n=== 4분류 후보 (절대 x 상대) ===")
easy = t.mean_grade >= t.mean_grade.median()
ours_ok = t.our_grade >= 2.0
print(f"쉬웠고 우리도 성공  : {(easy & ours_ok).sum():2d}개")
print(f"쉬웠는데 우리는 실패: {(easy & ~ours_ok).sum():2d}개  <- 04_실패사례 핵심")
print(f"어려운데 우리는 성공: {(~easy & ours_ok).sum():2d}개  <- 03_성공사례 핵심")
print(f"어렵고 우리도 실패  : {(~easy & ~ours_ok).sum():2d}개")
