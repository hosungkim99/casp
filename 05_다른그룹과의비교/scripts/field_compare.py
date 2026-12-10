#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
42팀 비교 — 공식 점수표 + 필드 자리 센서스만 쓴다. **대리 정답을 쓰지 않는다.**

출력
  tables/C_standings.csv       팀별 성적 + 자리 성향 (42행)
  tables/C_target_field.csv    타겟별 필드 현황 + 우리 위치 (80행)
  tables/C_head_to_head.csv    우리 대 각 팀 승패 (41행)
  tables/C_coverage_curve.csv  팀을 하나씩 더할 때의 누적 성공 (탐욕)
"""
import csv, os, statistics as st
from collections import defaultdict, Counter
from scipy.stats import spearmanr

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB  = f"{D}/tables"
OFF  = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
OURS = "077"
HIT  = 2.5

def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None

off = [r for r in csv.DictReader(open(OFF)) if r["assessment"].startswith("L01")]
cen = list(csv.DictReader(open(f"{TAB}/C_field_site_census.csv")))
groups  = sorted({r["group_id"] for r in off})
targets = sorted({r["assessment"] for r in off})

# 우리 생성 90개 중 최선 (03/04 표) — '만들었는가'를 보는 데만 쓴다
gen = {}
for p in (f"{D}/../03_성공사례/tables/S_choice_summary.csv",
          f"{D}/../04_실패사례/tables/F_choice_summary.csv"):
    for r in csv.DictReader(open(p)):
        gen[r["target"]] = r

# ── 팀별 집계 ───────────────────────────────────────────────────────────────
best  = defaultdict(dict)          # target -> group -> (grade, rmsd, pli)
for r in off:
    t, g = r["assessment"], r["group_id"]
    v = (num(r["pose_grade"]) if num(r["pose_grade"]) is not None else -1,
         -(num(r["bisy_rmsd"]) if num(r["bisy_rmsd"]) is not None else 1e9))
    cur = best[t].get(g)
    if cur is None or v > cur[0]:
        best[t][g] = (v, num(r["pose_grade"]), num(r["bisy_rmsd"]), num(r["lddt_pli"]))

site_t = defaultdict(lambda: defaultdict(set))   # group -> site -> targets
site_c = defaultdict(Counter)                    # group -> site -> copies
seen_t = defaultdict(set)
for r in cen:
    site_t[r["group"]][r["site"]].add(r["target"])
    site_c[r["group"]][r["site"]] += 1
    seen_t[r["group"]].add(r["target"])

succ = {g: {t for t in targets if (best[t].get(g, (None, -1))[1] or -1) >= 2} for g in groups}

stand = []
for g in groups:
    gl = [num(r["pose_grade"]) for r in off if r["group_id"] == g]
    gl = [x for x in gl if x is not None]
    rm = [best[t][g][2] for t in targets if g in best[t] and best[t][g][2] is not None]
    pl = [best[t][g][3] for t in targets if g in best[t] and best[t][g][3] is not None]
    nt = max(len(seen_t[g]), 1); nc = max(sum(site_c[g].values()), 1)
    stand.append(dict(group=g, is_ours=int(g == OURS), n_targets=len(seen_t[g]),
        succ_targets=len(succ[g]), grade_sum=int(sum(gl)),
        grade_per_copy=round(sum(gl)/max(len(gl), 1), 3),   # CASP 공식 평균과 분모가 다르다
        median_rmsd=round(st.median(rm), 2) if rm else None,
        mean_pli=round(st.mean(pl), 3) if pl else None,
        exosite_target_pct=round(100*len(site_t[g]["exosite"])/nt, 1),
        exosite_copy_pct=round(100*site_c[g]["exosite"]/nc, 1),
        zinc_target_pct=round(100*len(site_t[g]["아연 활성부위"])/nt, 1)))
stand.sort(key=lambda r: (-r["succ_targets"], -r["grade_sum"]))
for i, r in enumerate(stand, 1): r["rank_by_succ"] = i

# ── 타겟별 ─────────────────────────────────────────────────────────────────
pr = defaultdict(lambda: defaultdict(float))
for r in off:
    v = num(r["pocket_recall"])
    if v is not None:
        pr[r["assessment"]][r["group_id"]] = max(pr[r["assessment"]][r["group_id"]], v)
tf = []
for t in targets:
    d = best[t]
    order = sorted(d.items(), key=lambda kv: (-(kv[1][1] or -1),
                   kv[1][2] if kv[1][2] is not None else 1e9))
    rk = next(i for i, (g, _) in enumerate(order, 1) if g == OURS)
    gi = gen.get(t, {})
    tf.append(dict(target=t, n_teams=len(d),
        n_succ=sum(1 for g, v in d.items() if (v[1] or 0) >= 2),
        n_pocket=sum(1 for g, v in pr[t].items() if v >= 0.5),
        field_pocket_median=round(st.median(list(pr[t].values())), 2) if pr[t] else None,
        our_rank=rk, our_grade=d[OURS][1], our_rmsd=round(d[OURS][2], 2) if d[OURS][2] else None,
        our_success=int((d[OURS][1] or 0) >= 2),
        winner=order[0][0], winner_rmsd=round(order[0][1][2], 2) if order[0][1][2] else None,
        our_best_generated=gi.get("best_rmsd") or None,
        proxy_error=gi.get("proxy_rmsd_worst") or None))
# ── 승패 ───────────────────────────────────────────────────────────────────
h2h = []
for g in groups:
    if g == OURS: continue
    s = succ[g]; o = succ[OURS]
    h2h.append(dict(group=g, theirs_only=len(s-o), ours_only=len(o-s),
                    both=len(s & o), their_total=len(s), diff=len(s-o)-len(o-s)))
h2h.sort(key=lambda r: -r["diff"])
# ── 탐욕 누적 ───────────────────────────────────────────────────────────────
cov = set(succ[OURS]); curve = [dict(step=0, added=OURS, cumulative=len(cov))]
rest = {g: s for g, s in succ.items() if g != OURS}
while rest:
    g, s = max(rest.items(), key=lambda kv: len(kv[1]-cov))
    if not (s - cov): break
    cov |= s; rest.pop(g)
    curve.append(dict(step=len(curve), added=g, cumulative=len(cov)))

for nm, rws in (("C_standings", stand), ("C_target_field", tf),
                ("C_head_to_head", h2h), ("C_coverage_curve", curve)):
    with open(f"{TAB}/{nm}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rws[0].keys())); w.writeheader(); w.writerows(rws)
    print("저장:", f"tables/{nm}.csv", len(rws), "행")

me = next(r for r in stand if r["is_ours"])
gs = [r["group"] for r in stand]
rho, p = spearmanr([next(x["exosite_target_pct"] for x in stand if x["group"] == g) for g in gs],
                   [len(succ[g]) for g in gs])
print(f"\n우리: 성공 {me['succ_targets']}/80 · 성공 타겟 수 {me['rank_by_succ']}위/42 "
      f"· copy당 grade {me['grade_per_copy']} · 중앙 RMSD {me['median_rmsd']}")
print(f"타겟 단위 순위 중앙값 {st.median([r['our_rank'] for r in tf])} · 1위 {sum(1 for r in tf if r['our_rank']==1)}회")
print(f"42팀 합집합 {len(set().union(*succ.values()))}/80 · 우리 {len(succ[OURS])} · 탐욕 10팀이면 {curve[-1]['cumulative']}")
print(f"exosite 타겟 비율 ↔ 성공 타겟 수 : rho = {rho:+.2f}, p = {p:.2g}")
