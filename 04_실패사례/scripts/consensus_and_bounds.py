#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
04 폴더 추가 분석 3종 — 전부 이미 만들어 둔 표만 읽어서 계산한다(구조 재계산 없음).

  1) 합의 포켓을 '필터'로 썼을 때의 농축도        -> tables/F_consensus_filter.csv
  2) 선정 규칙 반사실 (합의 필터를 풀면?)          -> tables/F_selection_counterfactual.csv
  3) 실제 정답과의 오차 구간 (삼각부등식)          -> tables/F_true_error_bounds.csv

적중 = 대리 정답(그 타겟 1등 팀의 제출 구조)과 BiSyRMSD <= 2.5 A.
"""
import csv, os, statistics as st
from collections import defaultdict

D   = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T04 = f"{D}/tables"
T03 = f"{os.path.dirname(D)}/03_성공사례/tables"
HIT = 2.5

def rd(p): return list(csv.DictReader(open(p, encoding="utf-8")))

# ── 포즈 전수 (성공 29 + 실패 50) ────────────────────────────────────────────
poses, kind = defaultdict(list), {}
for path, k in ((f"{T03}/S_pose_level.csv", "성공"), (f"{T04}/F_pose_level.csv", "실패")):
    for r in rd(path):
        if r["our_rank"] in ("", "None") or r["rmsd_best_copy"] in ("", "None"):
            continue
        poses[r["target"]].append(dict(rank=int(float(r["our_rank"])),
                                       cov=int(float(r["coverage"])),
                                       ipt=float(r["ligand_iptm"]),
                                       d=float(r["rmsd_best_copy"])))
        kind[r["target"]] = k

# ── 1) 합의 포켓 = 필터 ──────────────────────────────────────────────────────
out1 = []
for lab, sel in (("전체", lambda t: True),
                 ("성공 타겟", lambda t: kind[t] == "성공"),
                 ("실패 타겟", lambda t: kind[t] == "실패")):
    ps = [p for t in poses if sel(t) for p in poses[t]]
    ins = [p for p in ps if p["cov"] >= 1]
    outp = [p for p in ps if p["cov"] == 0]
    hi, ho = sum(p["d"] <= HIT for p in ins), sum(p["d"] <= HIT for p in outp)
    out1.append(dict(group=lab, n_in=len(ins), hit_in=hi,
                     rate_in=round(100*hi/max(len(ins), 1), 1),
                     n_out=len(outp), hit_out=ho,
                     rate_out=round(100*ho/max(len(outp), 1), 1),
                     enrichment=round((hi/max(len(ins), 1))/max(ho/max(len(outp), 1), 1e-9), 1)))
    print(f"{lab:8} 안 {len(ins):5} (적중 {hi:4} = {out1[-1]['rate_in']:5.1f}%) | "
          f"밖 {len(outp):5} (적중 {ho:3} = {out1[-1]['rate_out']:4.1f}%)")

onlyout = [t for t in poses
           if any(p["d"] <= HIT for p in poses[t])
           and not any(p["d"] <= HIT and p["cov"] >= 1 for p in poses[t])]
print("정답권이 전부 합의 포켓 밖인 타겟:", onlyout)

# ── 2) 선정 반사실 ───────────────────────────────────────────────────────────
out2, tally = [], defaultdict(lambda: defaultdict(int))
for t, ps in poses.items():
    cur  = min(ps, key=lambda x: x["rank"])           # 현행 4키 정렬 1위
    alt  = max(ps, key=lambda x: x["ipt"])            # 합의 필터 제거
    outs = [x for x in ps if x["cov"] == 0]
    bout = max(outs, key=lambda x: x["ipt"]) if outs else None   # 합의 밖 대표 1개
    row = dict(target=t, outcome=kind[t],
               cur_rmsd=round(cur["d"], 3),        cur_hit=int(cur["d"] <= HIT),
               iptm_only_rmsd=round(alt["d"], 3),  iptm_only_hit=int(alt["d"] <= HIT),
               out_rep_rmsd=(round(bout["d"], 3) if bout else None),
               two_model_hit=int(cur["d"] <= HIT or (bout is not None and bout["d"] <= HIT)))
    out2.append(row)
    for key in ("cur_hit", "iptm_only_hit", "two_model_hit"):
        tally[key][kind[t]] += row[key]
ns = sum(v == "성공" for v in kind.values()); nf = len(kind) - ns
for key, lab in (("cur_hit", "현행 4키 정렬"), ("iptm_only_hit", "ligand_iptm 단독"),
                 ("two_model_hit", "현행 + 합의 밖 대표")):
    c = tally[key]
    print(f"{lab:18} 성공 {c['성공']:2}/{ns}  실패 {c['실패']:2}/{nf}  합 {c['성공']+c['실패']:2}/{len(kind)}")

# ── 3) 실제 오차 구간 (1 copy 한정) ─────────────────────────────────────────
out3 = []
for path, k in ((f"{T03}/S_choice_summary.csv", "성공"), (f"{T04}/F_choice_summary.csv", "실패")):
    for r in rd(path):
        if r["n_copies"] != "1":
            continue
        a, b, off = r["our_pick_rmsd"], r["proxy_rmsd_worst"], r["submitted_rmsd_official"]
        if "" in (a, b, off):
            continue
        a, b, off = float(a), float(b), float(off)
        lo, hi = abs(a - b), a + b
        out3.append(dict(target=r["target"], outcome=k, ours_vs_proxy=a, proxy_error=b,
                         lower=round(lo, 2), upper=round(hi, 2), official=off,
                         official_in_bound=int(lo - 1e-9 <= off <= hi + 1e-9),
                         verdict=("성공 확정" if hi <= HIT else "실패 확정" if lo > HIT else "판정 보류"),
                         proxy_reliable=r["proxy_reliable"]))
out3.sort(key=lambda r: (r["outcome"] != "성공", r["upper"]))
ok = sum(r["official_in_bound"] for r in out3)
print(f"\n오차 구간: 1 copy {len(out3)}개 · 공식값이 구간 안 {ok}/{len(out3)} "
      f"· 성공 확정 {sum(r['verdict']=='성공 확정' for r in out3)} "
      f"· 실패 확정 {sum(r['verdict']=='실패 확정' for r in out3)} "
      f"· 보류 {sum(r['verdict']=='판정 보류' for r in out3)}")
print("구간 폭 중앙값", round(st.median([r["upper"]-r["lower"] for r in out3]), 2), "A")

for name, rows in (("F_consensus_filter", out1), ("F_selection_counterfactual", out2),
                   ("F_true_error_bounds", out3)):
    with open(f"{T04}/{name}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("저장:", f"tables/{name}.csv", len(rows), "행")
