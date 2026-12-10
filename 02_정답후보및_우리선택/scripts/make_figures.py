#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""02 폴더 그림 5종."""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D    = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택"
FIG, TAB = f"{D}/figures", f"{D}/tables"
os.makedirs(FIG, exist_ok=True)
font_manager.fontManager.addfont(os.environ.get("KO_FONT", f"{ROOT}/presentation/fonts/NanumGothic.ttf"))
KO = font_manager.FontProperties(fname=os.environ.get("KO_FONT", f"{ROOT}/presentation/fonts/NanumGothic.ttf")).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False,
                     "figure.facecolor": "white", "axes.facecolor": "white"})

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, GRAY = "#191919", "#666666", "#e8e8e8", "#b4b4b4"

bk = pd.read_csv(f"{TAB}/L01_buckets.csv").set_index("target")
cf = pd.read_csv(f"{TAB}/L01_counterfactual.csv").set_index("target")
cc = pd.read_csv(f"{TAB}/L01_consensus_counterfactual.csv").set_index("target")
po = pd.read_csv(f"{TAB}/L01_pose_level.csv")


def bare(ax, grid="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8.5, length=3)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=.8, zorder=0)
        ax.set_axisbelow(True)


# ══════════════════════════════════════════ 1. 분류 분해
rows = [
    ("전체 80개 타겟", [("성공 29", 29, BLUE), ("실패 51", 51, ORANGE)]),
    ("└ 성공 29개", [("우리만 1", 1, BLUE), ("2~6팀 4", 4, "#7fb3ec"),
                     ("7팀 이상 24", 24, "#cfe2f8")]),
    ("└ 실패 51개", [("1번 실패(선택) 38", 38, ORANGE),
                     ("2번 실패(생성) 12", 12, AQUA), ("판정불가 1", 1, GRAY)]),
    ("   └ 1번 실패 38개", [("우리만 1", 1, ORANGE), ("일부 성공 25", 25, "#f9ab7e"),
                            ("전 팀 실패 12", 12, "#fdd9c2")]),
    ("   └ 2번 실패 12개", [("우리만 0", 0, AQUA), ("일부 성공 1", 1, "#66d2ba"),
                            ("전 팀 실패 11", 11, "#bfeee3")]),
]
fig, ax = plt.subplots(figsize=(10.2, 4.3))
H = .56
for i, (name, segs) in enumerate(rows):
    y = len(rows) - 1 - i
    x = 0
    for lab, v, col in segs:
        if v == 0:
            continue
        ax.barh(y, v, left=x, height=H, color=col, zorder=3)
        if v >= 3:
            ax.text(x + v / 2, y, lab, ha="center", va="center", fontsize=8.4,
                    color="white" if col in (BLUE, ORANGE, AQUA) else INK,
                    fontweight="bold", zorder=4)
        else:
            ax.text(x + v / 2, y - H / 2 - .13, lab, ha="center", va="top",
                    fontsize=7.6, color=INK2, zorder=4)
        x += v + 0.35
ax.set_yticks(range(len(rows))[::-1]); ax.set_yticklabels([r[0] for r in rows], fontsize=9, color=INK)
ax.set_xlim(0, 82); ax.set_ylim(-.7, len(rows) - .35)
bare(ax, grid="x"); ax.set_xlabel("타겟 수", fontsize=8.5, color=INK2)
ax.set_title("L01 80개 타겟 — 우리 성패와 커뮤니티 대조", fontsize=12.5, color=INK,
             fontweight="bold", loc="left", pad=14)
ax.text(0, 1.02, "성공 = 우리 제출본의 copy 중 하나 이상 pose_grade ≥ 2 (BiSyRMSD ≤ 2.5 Å)  ·  "
        "1번/2번 = 생성 포즈 90개에 2.5 Å 이내가 있었나",
        transform=ax.transAxes, fontsize=8, color=INK2, va="bottom")
fig.text(.005, .005, "출처: CASP17 ligand_all_pose_scores.csv · tables/L01_buckets.csv",
         fontsize=6.3, color=INK2)
fig.tight_layout(rect=[0, .02, 1, 1]); fig.savefig(f"{FIG}/fig1_분류분해.png", dpi=200); plt.close(fig)

# ══════════════════════════════════════════ 2. 커뮤니티 대조 산점도
fig, ax = plt.subplots(figsize=(9.6, 5.6))
style = {"성공": (BLUE, "o", "성공"), "1번 실패": (ORANGE, "s", "1번 실패 — 정답권 포즈 보유"),
         "2번 실패": (AQUA, "^", "2번 실패 — 정답권 포즈 없음"),
         "판정불가": (GRAY, "D", "판정 불가")}
rng = np.random.default_rng(0)
JIT = {t: float(v) for t, v in zip(bk.index, rng.normal(0, .18, len(bk)))}
for key, (col, mk, lab) in style.items():
    sub = bk[bk.ftype.map(lambda f: ("성공" if f in ("완전성공", "부분성공") else f)) == key] \
        if key == "성공" else bk[bk.ftype == key]
    ax.scatter(sub.teams_any + np.array([JIT[t] for t in sub.index]), sub.our_rmsd_best,
               s=46, c=col, marker=mk, lw=1.1, edgecolor="white", zorder=4, label=f"{lab} ({len(sub)})")
ax.axhline(2.5, color=INK2, lw=1.2, ls="--", zorder=2)
ax.text(41.6, 2.35, "성공선 2.5 Å", ha="right", va="top", fontsize=8, color=INK2)
ax.axvspan(-1.2, 0.6, color="#f6f6f6", zorder=1)
ax.text(-.3, .55, "42팀 전원 실패", fontsize=8, color=INK2, rotation=90, va="bottom")
ann = {"L011177": ("42팀 중 우리만 성공", 16, -6), "L010322": ("우리만 실패 (2.58 Å)", -105, 26),
       "L010363": ("유일한 생성 실패", 16, 10), "L011043": ("5팀만 성공", 16, -16)}
for t, (txt, dx, dy) in ann.items():
    r = bk.loc[t]
    ax.annotate(f"{t}\n{txt}", (r.teams_any + JIT[t], r.our_rmsd_best),
                textcoords="offset points", xytext=(dx, dy), fontsize=7.8, color=INK,
                ha="left" if dx > 0 else "right",
                arrowprops=dict(arrowstyle="-", color=GRAY, lw=.9, shrinkA=0, shrinkB=3), zorder=5)
ax.set_yscale("log"); ax.set_yticks([1, 2, 5, 10, 20, 40])
ax.set_yticklabels(["1", "2", "5", "10", "20", "40"])
ax.set_xlim(-1.4, 42); ax.set_ylim(.5, 60)
bare(ax, grid="both"); ax.grid(color=GRID, lw=.8)
ax.set_xlabel("주 결합자리를 맞힌 팀 수 (42팀 중, 우리 포함)", fontsize=9, color=INK2)
ax.set_ylabel("우리 제출본의 최선 BiSyRMSD (Å, 로그)", fontsize=9, color=INK2)
ax.set_title("타겟이 쉬웠나, 우리가 잘했나 — 커뮤니티 성적과의 대조", fontsize=12.5,
             color=INK, fontweight="bold", loc="left", pad=32)
ax.legend(frameon=False, fontsize=8.3, labelcolor=INK2, ncol=4, handletextpad=.4,
          loc="lower left", bbox_to_anchor=(0, 1.005), columnspacing=1.4)
fig.text(.005, .005, "출처: CASP17 ligand_all_pose_scores.csv · 점 하나 = 타겟 하나 (80개). x축 지터 ±0.18",
         fontsize=6.3, color=INK2)
fig.tight_layout(rect=[0, .02, 1, 1]); fig.savefig(f"{FIG}/fig2_커뮤니티대조.png", dpi=200); plt.close(fig)

# ══════════════════════════════════════════ 3. 선택 손실 덤벨
d = cc.sort_values("our_pick_rmsd")
fig, ax = plt.subplots(figsize=(9.2, 4.6))
y = np.arange(len(d))
ax.hlines(y, d.oracle_rmsd, d.our_pick_rmsd, color=GRAY, lw=2.4, zorder=2)
ax.scatter(d.oracle_rmsd, y, s=70, c=BLUE, zorder=4, edgecolor="white", lw=1.2,
           label="90개 생성 포즈 중 최선 (오라클)")
ax.scatter(d.our_pick_rmsd, y, s=70, c=ORANGE, marker="s", zorder=4, edgecolor="white", lw=1.2,
           label="우리가 실제로 고른 포즈")
ax.axvline(2.5, color=INK2, lw=1.2, ls="--", zorder=1)
ax.text(2.62, -.62, "성공선 2.5 Å", fontsize=8, color=INK2, va="bottom")
ax.set_ylim(-.9, len(d) - .4)
for i, (t, r) in enumerate(d.iterrows()):
    ax.text(max(r.our_pick_rmsd, r.oracle_rmsd) * 1.12, i,
            f"+{r.our_pick_rmsd - r.oracle_rmsd:.1f} Å", fontsize=7.4, color=INK2, va="center")
ax.set_yticks(y); ax.set_yticklabels(d.index, fontsize=8.6, color=INK)
ax.set_xscale("log"); ax.set_xticks([0.3, 1, 2.5, 5, 10, 30])
ax.set_xticklabels(["0.3", "1", "2.5", "5", "10", "30"])
ax.set_xlim(.22, 70); bare(ax, grid="x")
ax.set_xlabel("대리 정답과의 RMSD (Å, 로그)", fontsize=9, color=INK2)
ax.set_title("만들어 놓고 고르지 못한 거리 — 1번 실패 9개", fontsize=12.5, color=INK,
             fontweight="bold", loc="left", pad=14)
ax.text(0, 1.02, "1 copy이면서 대리 정답이 신뢰 가능한(모든 copy ≤ 2.5 Å) 타겟만. 선택 손실 중앙값 2.15 Å",
        transform=ax.transAxes, fontsize=8, color=INK2, va="bottom")
ax.legend(frameon=False, fontsize=8.3, labelcolor=INK2, loc="lower right", handletextpad=.4)
fig.text(.005, .005, "출처: tables/L01_consensus_counterfactual.csv", fontsize=6.3, color=INK2)
fig.tight_layout(rect=[0, .02, 1, 1]); fig.savefig(f"{FIG}/fig3_선택손실.png", dpi=200); plt.close(fig)

# ══════════════════════════════════════════ 4. 반사실 — 다른 기준으로 골랐다면
sub = cf[(cf.reliable) & (cf.n_copies == 1)]
items = [("무작위로 골랐을 때 기대값", sub.p_random.sum(), GRAY),
         ("ligand_iptm  ← 우리가 쓴 기준", int((sub.ligand_iptm <= 2.5).sum()), ORANGE),
         ("iptm", int((sub.iptm <= 2.5).sum()), GRAY),
         ("ptm", int((sub.ptm <= 2.5).sum()), GRAY),
         ("pLDDT", int((sub.plddt <= 2.5).sum()), GRAY),
         ("배향 합의 클러스터 medoid", int((cc.consensus_medoid_rmsd <= 2.5).sum()), GRAY),
         ("ranking_score (최선의 대안)", int((sub.ranking_score_native <= 2.5).sum()), GRAY),
         ("오라클 — 합의 포켓 안 최선", int((sub.oracle <= 2.5).sum()), BLUE),
         ("오라클 — 생성 포즈 90개 전체 최선", int((cc.oracle_rmsd <= 2.5).sum()), BLUE)]
fig, ax = plt.subplots(figsize=(9.0, 4.6))
y = np.arange(len(items))[::-1]
for yy, (lab, v, col) in zip(y, items):
    ax.barh(yy, v, height=.6, color=col, zorder=3)
    ax.text(v + .12, yy, f"{v:.1f}/9" if isinstance(v, float) else f"{v}/9",
            va="center", fontsize=8.6, color=INK,
            fontweight="bold" if col != GRAY else "normal")
ax.set_yticks(y); ax.set_yticklabels([i[0] for i in items], fontsize=9, color=INK)
for tick, (lab, v, col) in zip(ax.get_yticklabels(), items):
    if col == ORANGE: tick.set_fontweight("bold")
ax.set_xlim(0, 10.2); bare(ax, grid="x")
ax.set_xlabel("9개 타겟 중 2.5 Å 이내를 고른 횟수", fontsize=9, color=INK2)
ax.set_title("어떤 기준으로 골라도 무작위와 다르지 않았다", fontsize=12.5, color=INK,
             fontweight="bold", loc="left", pad=14)
ax.text(0, 1.02, "같은 90개 포즈에서 기준만 바꿔 다시 고른 결과. confidence 5종과 바로 위 오라클은 합의 포켓 안에서, 나머지는 90개 전체에서 고른다",
        transform=ax.transAxes, fontsize=8, color=INK2, va="bottom")
fig.text(.005, .005, "출처: tables/L01_counterfactual.csv, L01_consensus_counterfactual.csv",
         fontsize=6.3, color=INK2)
fig.tight_layout(rect=[0, .02, 1, 1]); fig.savefig(f"{FIG}/fig4_반사실.png", dpi=200); plt.close(fig)

# ══════════════════════════════════════════ 5. confidence vs 정확도
keys = pd.read_csv(f"{TAB}/L01_choice_keys.csv").set_index("target")
pick = ["L011057", "L010322", "L010547"]
fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.9))
for ax, t in zip(axes, pick):
    g = po[(po.target == t)].dropna(subset=["our_rank"])
    ax.scatter(g.ligand_iptm, g.rmsd_best_copy, s=26, c=GRAY, alpha=.75,
               edgecolor="white", lw=.6, zorder=3)
    r1 = g.loc[g.our_rank.idxmin()]; ob = g.loc[g.rmsd_best_copy.idxmin()]
    ax.scatter([r1.ligand_iptm], [r1.rmsd_best_copy], s=110, c=ORANGE, marker="s",
               edgecolor="white", lw=1.4, zorder=5)
    ax.scatter([ob.ligand_iptm], [ob.rmsd_best_copy], s=110, c=BLUE,
               edgecolor="white", lw=1.4, zorder=5)
    ax.annotate("우리 1등", (r1.ligand_iptm, r1.rmsd_best_copy), textcoords="offset points",
                xytext=(-9, 7), ha="right", fontsize=8, color=ORANGE, fontweight="bold")
    ax.annotate("최선", (ob.ligand_iptm, ob.rmsd_best_copy), textcoords="offset points",
                xytext=(0, -16), ha="center", fontsize=8, color=BLUE, fontweight="bold")
    ax.axhline(2.5, color=INK2, lw=1, ls="--", zorder=2)
    rho = keys.loc[t, "rho"]; pv = keys.loc[t, "pval"]
    ax.set_title(f"{t}   ρ = {rho:+.2f}" + ("  (p<0.001)" if pv < .001 else f"  (p={pv:.3f})"),
                 fontsize=10, color=INK, loc="left", pad=8)
    bare(ax, grid="both"); ax.grid(color=GRID, lw=.8)
    ax.set_yscale("log"); ax.set_yticks([0.3, 1, 2.5, 5, 10, 30])
    ax.set_yticklabels(["0.3", "1", "2.5", "5", "10", "30"])
    ax.set_ylim(.2, 60)
    ax.set_xlabel("ligand_iptm  (모델이 말하는 확신)", fontsize=8.3, color=INK2)
axes[0].set_ylabel("대리 정답과의 RMSD (Å, 로그)", fontsize=8.8, color=INK2)
fig.suptitle("모델의 확신은 포즈의 정확도를 가리키지 않았다", fontsize=12.5, color=INK,
             fontweight="bold", x=.008, ha="left", y=.995)
fig.text(.008, .945, "점 하나 = 생성 포즈 1개(타겟당 90개). 점선 = 성공선 2.5 Å. "
         "ρ > 0 은 '확신이 높을수록 더 틀렸다'는 뜻", fontsize=8, color=INK2)
fig.text(.005, .005, "출처: tables/L01_pose_level.csv", fontsize=6.3, color=INK2)
fig.tight_layout(rect=[0, .02, 1, .93]); fig.savefig(f"{FIG}/fig5_확신과정확도.png", dpi=200); plt.close(fig)

print("저장 완료:")
for f in sorted(os.listdir(FIG)):
    print("  figures/" + f)
