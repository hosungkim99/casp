#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""05 폴더 차트 4종."""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

R = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D = f"{R}/CASP_presentation/05_다른그룹과의비교"
FIG, TAB = f"{D}/figures", f"{D}/tables"
F = os.environ.get("KO_FONT", f"{R}/presentation/fonts/NanumGothic.ttf")
font_manager.fontManager.addfont(F)
KO = font_manager.FontProperties(fname=F).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False,
                     "figure.facecolor": "white", "axes.facecolor": "white"})
BLUE, ORANGE, AQUA, PURPLE = "#257de0", "#f47230", "#00b894", "#8a4fd0"
INK, INK2, GRID, GRAY = "#191919", "#666666", "#e8e8e8", "#b4b4b4"

def bare(ax, grid="y"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8.8, length=3)
    if grid: ax.grid(axis=grid, color=GRID, lw=.8); ax.set_axisbelow(True)

S  = pd.read_csv(f"{TAB}/C_standings.csv", dtype={"group": str})
TF = pd.read_csv(f"{TAB}/C_target_field.csv")
CV = pd.read_csv(f"{TAB}/C_coverage_curve.csv", dtype={"added": str})

# ═══ 1. 팀 순위 — 성공 타겟 수
fig, ax = plt.subplots(figsize=(10.2, 4.6))
x = np.arange(len(S))
col = [ORANGE if o else GRAY for o in S.is_ours]
ax.bar(x, S.succ_targets, color=col, width=.74, zorder=3)
i = int(np.where(S.is_ours == 1)[0][0])
ax.annotate(f"우리 (077)\n29개 · 공동 1위", (i, S.succ_targets.iloc[i]),
            textcoords="offset points", xytext=(6, 26), fontsize=9.6, color=ORANGE,
            fontweight="bold", arrowprops=dict(arrowstyle="-", color=ORANGE, lw=1.1))
ax.axhline(56, color=BLUE, ls="--", lw=1.4, zorder=2)
ax.text(41.5, 57, "42팀 합집합 56개 — 누구라도 맞힌 타겟", ha="right", fontsize=9,
        color=BLUE, fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels(S.group, fontsize=6.4, rotation=90, color=INK2)
ax.set_ylim(0, 62); ax.set_ylabel("성공한 타겟 수 (80개 중)", fontsize=9.3, color=INK2)
bare(ax)
ax.set_title("팀별 성적 — 개별로는 아무도 36%를 넘지 못했다", fontsize=13, color=INK,
             fontweight="bold", loc="left", pad=30)
ax.text(0, 1.028, "성공 = 그 타겟의 copy 하나라도 CASP 공식 pose_grade ≥ 2. 42팀 전원 · L01 80개 타겟",
        transform=ax.transAxes, fontsize=9.2, color=INK2, va="bottom")
fig.text(.006, .012, "출처: tables/C_standings.csv (CASP 공식 점수표) · 가로축 = 그룹 번호",
         fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .03, 1, 1]); fig.savefig(f"{FIG}/fig1_팀별_성적.png", dpi=190); plt.close(fig)

# ═══ 2. 보완성 곡선
fig, ax = plt.subplots(figsize=(9.4, 4.8))
ax.plot(CV.step, CV.cumulative, color=BLUE, lw=2.4, marker="o", ms=8,
        mfc="white", mew=2, zorder=4)
ax.scatter([0], [CV.cumulative.iloc[0]], s=150, color=ORANGE, zorder=5)
for _, r in CV.iterrows():
    ax.annotate(f"{int(r.cumulative)}", (r.step, r.cumulative), textcoords="offset points",
                xytext=(0, 13), ha="center", fontsize=9, color=INK, fontweight="bold")
ax.axhline(56, color=GRAY, ls="--", lw=1.2, zorder=2)
ax.text(1.6, 58.4, "천장 56개 — 42팀 전원의 합집합", ha="left", fontsize=8.8, color=INK2)
ax.axhline(80, color=GRID, lw=1.2)
ax.annotate("우리 혼자 29개", (0, 29), textcoords="offset points", xytext=(16, -22),
            fontsize=9.6, color=ORANGE, fontweight="bold",
            arrowprops=dict(arrowstyle="-", color=ORANGE, lw=1.1, shrinkB=9))
ax.set_xticks(CV.step)
ax.set_xticklabels([f"우리" if i == 0 else f"+{g}" for i, g in zip(CV.step, CV.added)],
                   fontsize=9, color=INK)
ax.set_ylim(0, 84); ax.set_ylabel("누적 성공 타겟 수 (80개 중)", fontsize=9.3, color=INK2)
bare(ax)
ax.set_title("팀을 하나만 더해도 29 → 39", fontsize=13, color=INK, fontweight="bold",
             loc="left", pad=30)
ax.text(0, 1.028, "우리에서 출발해 '새로 맞히는 타겟이 가장 많은 팀'을 차례로 더했을 때 (탐욕적 누적). "
        "팀들은 서로 다른 타겟을 맞혔다", transform=ax.transAxes, fontsize=9.2, color=INK2, va="bottom")
fig.text(.006, .012, "출처: tables/C_coverage_curve.csv", fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .03, 1, 1]); fig.savefig(f"{FIG}/fig2_팀_보완성.png", dpi=190); plt.close(fig)

# ═══ 3. exosite 비율 ↔ 성적
from scipy.stats import spearmanr
rho, p = spearmanr(S.exosite_target_pct, S.succ_targets)
fig, ax = plt.subplots(figsize=(9.4, 5.0))
m = S.is_ours == 1
ax.scatter(S[~m].exosite_target_pct, S[~m].succ_targets, s=72, c=BLUE,
           edgecolor="white", lw=1.2, zorder=4)
ax.scatter(S[m].exosite_target_pct, S[m].succ_targets, s=210, c=ORANGE,
           edgecolor="white", lw=2, zorder=5)
ax.annotate("우리 (077)\n78/80 타겟 · 성공 29", (float(S[m].exosite_target_pct), float(S[m].succ_targets)),
            textcoords="offset points", xytext=(-150, -6), fontsize=9.6, color=ORANGE,
            fontweight="bold", arrowprops=dict(arrowstyle="-", color=ORANGE, lw=1.1))
bare(ax, grid="both"); ax.grid(color=GRID, lw=.8)
ax.set_xlabel("한 copy라도 allosteric exosite에 놓은 타겟 비율 (%)", fontsize=9.3, color=INK2)
ax.set_ylabel("성공한 타겟 수 (80개 중)", fontsize=9.3, color=INK2)
ax.set_xlim(-4, 105); ax.set_ylim(-2, 34)
ax.set_title(f"exosite로 간 팀이 이겼다   (ρ = {rho:+.2f}, p = {p:.0e})", fontsize=13,
             color=INK, fontweight="bold", loc="left", pad=30)
ax.text(0, 1.028, "점 하나 = 팀 하나(42팀). 자리 판정은 각 팀 자신의 구조 안에서 리간드–단백질 접촉으로만 했다",
        transform=ax.transAxes, fontsize=9.2, color=INK2, va="bottom")
fig.text(.006, .012, "출처: tables/C_standings.csv + tables/C_field_site_census.csv", fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .03, 1, 1]); fig.savefig(f"{FIG}/fig3_exosite와_성적.png", dpi=190); plt.close(fig)

# ═══ 4. 필드 전체의 병 — 포켓은 찾고 포즈에서 진다
off = pd.read_csv(f"{R}/presentation/data_official/ligand_all_pose_scores.csv", dtype={"group_id": str})
off = off[off.assessment.str.startswith("L01")].dropna(subset=["pose_grade"])
cnt = off.pose_grade.astype(int).value_counts().sort_index()
fig, ax = plt.subplots(figsize=(9.4, 3.4))
labs = ["grade 0\n자리를 못 찾음", "grade 1\n자리는 찾고 포즈가 틀림",
        "grade 2 — 포즈 맞음", "grade 3 — 포즈·상호작용 맞음"]
dy   = [-.42, -.42, -.42, -.70]
ha   = ["center", "center", "right", "right"]
dx   = [0, 0, 0, 0]
cols = [GRAY, ORANGE, BLUE, AQUA]
left = 0; tot = cnt.sum()
for g, c in zip(range(4), cols):
    v = int(cnt.get(g, 0))
    ax.barh(0, v, left=left, color=c, height=.5, zorder=3)
    ax.text(left + v/2, 0, f"{v}\n{100*v/tot:.1f}%", ha="center", va="center",
            fontsize=9.6, color="white" if g != 1 else "white", fontweight="bold")
    anchor = left + v/2 if g < 2 else left + v
    ax.plot([anchor, anchor], [-.27, dy[g] + .04], color=GRID, lw=.9, zorder=2)
    ax.text(anchor, dy[g], labs[g], ha=ha[g], va="top", fontsize=8.8, color=INK2)
    left += v
ax.set_xlim(0, tot); ax.set_ylim(-1.1, .6); ax.axis("off")
ax.set_title("필드 전체가 같은 곳에서 멈췄다 — 42팀 제출 5,359 copy", fontsize=13,
             color=INK, fontweight="bold", loc="left", pad=28)
ax.text(0, 1.10, "자리를 찾은 copy(grade ≥ 1) 중 76.9%가 거기서 멈췄다. 우리만의 병이 아니다",
        transform=ax.transAxes, fontsize=9.2, color=INK2, va="bottom")
fig.text(.006, .03, "출처: CASP 공식 점수표 (ligand_all_pose_scores.csv), L01 80개 타겟 · 42팀",
         fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .06, 1, 1]); fig.savefig(f"{FIG}/fig4_필드의_병.png", dpi=190); plt.close(fig)
print("saved 4 charts")
