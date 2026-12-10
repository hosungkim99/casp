#!/usr/bin/env python
"""
L01 80개 타겟을 성공·실패 유형으로 분류한다.

★ 성공선은 copy 평균이 아니라 **copy 단위**로 본다.
  2 copy 타겟에서 (grade 3, grade 1)은 평균 2.0이라 '성공'처럼 보이지만
  실제로는 결합자리 하나를 완전히 놓친 것이므로 '부분성공'으로 분류해야 한다.

정의
  copy 성공      : pose_grade >= 2  (BiSyRMSD <= 2.5 A)
  S1 완전성공    : 모든 copy 성공
  S2 부분성공    : 일부 copy만 성공 (주 copy는 맞춤)
  실패           : 어떤 copy도 성공 못 함
    F1 우리만 놓침 : 주 copy를 맞춘 팀 >= 20
    F2 포켓만 찾음 : 우리 최고 grade == 1, 맞춘 팀 1~19
    F3 포켓부터 실패: 우리 최고 grade == 0, 맞춘 팀 1~19
    F4 공통 난제   : 주 copy를 맞춘 팀 == 0

출력
  tables/L01_case_classification.csv / .md
"""
import pandas as pd
import os

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
SRC = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
SMI = f"{ROOT}/presentation/data_official/L01.smiles.stage2.csv"
OUT = f"{ROOT}/CASP_presentation/01_문제정의_성적"
OURS = 77

df = pd.read_csv(SRC)
df = df[df.assessment.str.startswith("L01")].copy()
df["pose_grade"] = df.pose_grade.fillna(0.0)

smi = pd.read_csv(SMI)
smi.columns = ["target", "lig_code", "smiles", "stoich",
               "cof_code", "cof_smiles", "cof_stoich"]
stoich = smi.set_index("target").stoich
ligcode = smi.set_index("target").lig_code
smiles = smi.set_index("target").smiles

targets = sorted(df.assessment.unique())
groups = sorted(df.group_id.unique())

# (타겟, 그룹) -> copy별 grade 리스트 (제출 안 한 copy 는 0 으로 채움)
gk = df.groupby(["assessment", "group_id"])
rec = {}
for (t, g), sub in gk:
    gr = sorted(sub.pose_grade.tolist(), reverse=True)
    gr += [0.0] * (stoich[t] - len(gr))          # 미제출 copy = 0
    rec[(t, g)] = gr

rows = []
for t in targets:
    n = stoich[t]
    # 팀별 집계
    any_ok = all_ok = avg_ok = 0
    for g in groups:
        gr = rec.get((t, g), [0.0] * n)
        if max(gr) >= 2: any_ok += 1
        if min(gr) >= 2: all_ok += 1
        if sum(gr) / n >= 2: avg_ok += 1

    our = rec.get((t, OURS), [0.0] * n)
    our_best, our_worst, our_avg = max(our), min(our), sum(our) / n

    if our_worst >= 2:
        cat, label = "S1", "완전성공"
    elif our_best >= 2:
        cat, label = "S2", "부분성공"
    elif any_ok == 0:
        cat, label = "F4", "공통 난제"
    elif any_ok >= 20:
        cat, label = "F1", "우리만 놓침"
    elif our_best >= 1:
        cat, label = "F2", "포켓만 찾음"
    else:
        cat, label = "F3", "포켓부터 실패"

    ours_rows = df[(df.assessment == t) & (df.group_id == OURS)]
    rows.append(dict(
        target=t, lig_code=ligcode[t], n_copies=n,
        cat=cat, label=label,
        our_grades="/".join(f"{x:.0f}" for x in our),
        our_best=our_best, our_worst=our_worst, our_avg=round(our_avg, 3),
        our_rmsd_best=round(ours_rows.bisy_rmsd.min(), 2) if len(ours_rows) else None,
        our_rmsd_worst=round(ours_rows.bisy_rmsd.max(), 2) if len(ours_rows) else None,
        our_pli_best=round(ours_rows.lddt_pli.max(), 3) if len(ours_rows) else None,
        our_pocket_best=round(ours_rows.pocket_recall.max(), 2) if len(ours_rows) else None,
        teams_any=any_ok, teams_all=all_ok, teams_avg=avg_ok,
    ))

t = pd.DataFrame(rows).set_index("target")
order = ["S1", "S2", "F1", "F2", "F3", "F4"]
t["_o"] = t.cat.map({c: i for i, c in enumerate(order)})
t = t.sort_values(["_o", "teams_any"], ascending=[True, False]).drop(columns="_o")
t.to_csv(f"{OUT}/tables/L01_case_classification.csv")

# ---------------------------------------------------------------- 보고
print("=== 분류 결과 (copy 단위 기준) ===")
names = {"S1": "완전성공", "S2": "부분성공(주copy만)", "F1": "우리만 놓침",
         "F2": "포켓만 찾음", "F3": "포켓부터 실패", "F4": "공통 난제"}
for c in order:
    print(f"  {c} {names[c]:20s}: {(t.cat == c).sum():2d}개")
print(f"  {'합계':24s}: {len(t)}개")

print(f"\n적어도 주 copy 성공: {(t.cat.isin(['S1','S2'])).sum()}/80 "
      f"({100*(t.cat.isin(['S1','S2'])).mean():.0f}%)  |  완전성공 {(t.cat=='S1').sum()}/80 "
      f"({100*(t.cat=='S1').mean():.0f}%)")

print("\n=== 세 가지 집계 방식이 '맞춘 팀 수'를 다르게 센다 ===")
print("  teams_any = 한 copy라도 맞춘 팀 / teams_avg = 평균>=2 인 팀 / teams_all = 전 copy 맞춘 팀")
multi = t[t.n_copies > 1]
print(f"  multi-copy 타겟 {len(multi)}개 평균:  any {multi.teams_any.mean():.1f} "
      f"/ avg {multi.teams_avg.mean():.1f} / all {multi.teams_all.mean():.1f}")

print("\n=== copy 수별 우리 완전성공률 ===")
for n in sorted(t.n_copies.unique()):
    s = t[t.n_copies == n]
    all_team = sum((rec.get((tt, g), [0.0]*n) and min(rec.get((tt, g), [0.0]*n)) >= 2)
                   for tt in s.index for g in groups)
    print(f"  {n} copy ({len(s):2d}개): 우리 {(s.cat=='S1').sum():2d}/{len(s):2d} "
          f"= {100*(s.cat=='S1').mean():4.0f}%   |  42팀 전체 {100*all_team/(len(s)*42):4.1f}%")

print("\n=== S2 부분성공 — 주 copy는 맞고 나머지를 놓친 타겟 ===")
print(t[t.cat == "S2"][["lig_code", "n_copies", "our_grades", "our_rmsd_best",
                        "our_rmsd_worst", "teams_any", "teams_all"]].to_string())

print("\n=== F1 우리만 놓침 ===")
print(t[t.cat == "F1"][["lig_code", "n_copies", "our_grades", "our_rmsd_best",
                        "our_pli_best", "our_pocket_best", "teams_any"]].to_string())

print("\n=== S1 완전성공 ===")
print(t[t.cat == "S1"][["lig_code", "n_copies", "our_grades", "our_rmsd_best",
                        "our_pli_best", "teams_any"]].to_string())

# Markdown
lines = ["# L01 성공·실패 사례 분류 (copy 단위 기준)", "",
         "성공선 = copy 하나의 `pose_grade >= 2` (BiSyRMSD <= 2.5 Å).",
         "타겟 평균이 아니라 **copy 하나씩** 본다.", "",
         "| 유형 | 개수 | 뜻 |", "|---|---:|---|"]
meaning = {"S1": "모든 copy 성공", "S2": "주 copy만 성공, 나머지 놓침",
           "F1": "주 copy 맞춘 팀 20 이상인데 우리는 실패",
           "F2": "우리 최고 grade 1 — 포켓은 찾고 포즈 틀림",
           "F3": "우리 최고 grade 0 — 포켓부터 틀림",
           "F4": "42팀 중 아무도 주 copy를 못 맞춤"}
for c in order:
    lines.append(f"| **{c} {names[c]}** | {(t.cat==c).sum()} | {meaning[c]} |")
lines += ["", "## 전체 타겟", "",
          "| 유형 | 타겟 | 리간드 | copy | 우리 grade | 최소 RMSD | 최대 RMSD | "
          "한copy↑ 팀 | 전copy 팀 |",
          "|---|---|---|---:|---|---:|---:|---:|---:|"]
for tgt, r in t.iterrows():
    lines.append(f"| {r['cat']} | {tgt} | {r.lig_code} | {r.n_copies} | {r.our_grades} | "
                 f"{r.our_rmsd_best} | {r.our_rmsd_worst} | {r.teams_any} | {r.teams_all} |")
open(f"{OUT}/tables/L01_case_classification.md", "w").write("\n".join(lines) + "\n")
print(f"\n저장: tables/L01_case_classification.csv / .md")
