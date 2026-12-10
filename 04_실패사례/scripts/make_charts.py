#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""04 폴더 분석 차트 3종 — fig2 실패의 지형 / fig4 합의의 단단함 / fig5 어디서 무너졌나."""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import os

R   = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D   = f"{R}/CASP_presentation/04_실패사례"
FIG, TAB = f"{D}/figures", f"{D}/tables"
T02, T03 = f"{R}/CASP_presentation/02_정답후보및_우리선택/tables", f"{R}/CASP_presentation/03_성공사례/tables"
F = os.environ.get("KO_FONT", f"{R}/presentation/fonts/NanumGothic.ttf")
font_manager.fontManager.addfont(F)
KO = font_manager.FontProperties(fname=F).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False,
                     "figure.facecolor": "white", "axes.facecolor": "white"})
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, GRAY = "#191919", "#666666", "#e8e8e8", "#b4b4b4"
PURPLE = "#8a4fd0"
CASES = ["L010322", "L010123", "L010738", "L010363", "L011057"]


def bare(ax, grid="y"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8.8, length=3)
    if grid: ax.grid(axis=grid, color=GRID, lw=.8); ax.set_axisbelow(True)


fc = pd.read_csv(f"{TAB}/F_choice_summary.csv").set_index("target")
fi = pd.read_csv(f"{TAB}/F_interactions.csv").set_index("target")
si = pd.read_csv(f"{T03}/S_interactions.csv").set_index("target")
cv = pd.read_csv(f"{T03}/L01_pocket_convergence.csv").set_index("target")
bk = pd.read_csv(f"{T02}/L01_buckets.csv").set_index("target")
off = pd.read_csv(f"{R}/presentation/data_official/ligand_all_pose_scores.csv", dtype={"group_id": str})
off = off[(off.assessment.str.startswith("L01")) & (off.group_id == "077")]
rmsd = off.groupby("assessment").bisy_rmsd.min()

# ═══════════════ fig2 — 실패 51개의 지형
TIERS = [(2.5, 5, "① 2.5~5 Å\n같은 주머니, 자세가 어긋남"),
         (5, 10, "② 5~10 Å\n주머니를 벗어남"),
         (10, 25, "③ 10~25 Å\n다른 자리"),
         (25, 1e9, "④ 25 Å 이상\n단백질의 반대편")]
fail = [t for t in bk.index if bk.loc[t, "outcome"] == "실패"]
rows = []
for lo, hi, lab in TIERS:
    ts = [t for t in fail if lo <= rmsd.get(t, np.nan) < hi]
    n1 = sum(1 for t in ts if str(bk.loc[t, "ftype"]) == "1번 실패")
    n2 = sum(1 for t in ts if str(bk.loc[t, "ftype"]) == "2번 실패")
    pr = [fi.loc[t, "official_pocket_recall"] for t in ts if t in fi.index]
    hr = [fc.loc[t, "hit_rate"] for t in ts if t in fc.index]
    rows.append(dict(lab=lab, n=len(ts), n1=n1, n2=n2, other=len(ts)-n1-n2,
                     pr=np.median(pr) if pr else np.nan,
                     hr=np.median(hr) if hr else np.nan))
R2 = pd.DataFrame(rows)

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.4, 4.9), gridspec_kw=dict(width_ratios=[1.52, 1]))
y = np.arange(len(R2))[::-1]
ax.barh(y, R2.n1, color=ORANGE, height=.56, label="1번 실패 — 90개 안에 정답이 있었다")
ax.barh(y, R2.n2, left=R2.n1, color=BLUE, height=.56, label="2번 실패 — 90개 안에 정답이 없었다")
ax.barh(y, R2.other, left=R2.n1+R2.n2, color=GRAY, height=.56, label="판정 불가")
for yy, r in zip(y, R2.itertuples()):
    ax.text(r.n + .7, yy, f"{r.n}개", va="center", fontsize=11, color=INK, fontweight="bold")
    if r.n1: ax.text(r.n1/2, yy, str(r.n1), va="center", ha="center", fontsize=9.6, color="white", fontweight="bold")
    if r.n2: ax.text(r.n1 + r.n2/2, yy, str(r.n2), va="center", ha="center", fontsize=9.6, color="white", fontweight="bold")
ax.set_yticks(y); ax.set_yticklabels(R2.lab, fontsize=10, color=INK)
ax.set_xlim(0, 34); bare(ax, grid="x")
ax.set_xlabel("타겟 수", fontsize=9.3, color=INK2)
ax.legend(loc="lower right", frameon=False, fontsize=9, bbox_to_anchor=(1.02, -.03))
ax.set_title("실패 51개는 어떻게 틀렸나", fontsize=13.5, color=INK, fontweight="bold", loc="left", pad=30)
ax.text(0, 1.035, "우리 제출본의 공식 BiSyRMSD 로 나눈 구간. 색은 생성이 정답을 만들었는지 여부",
        transform=ax.transAxes, fontsize=9.3, color=INK2, va="bottom")

w = .36
ax2.barh(y + w/2, R2.pr*100, color=AQUA, height=w, label="공식 pocket_recall (중앙값)")
ax2.barh(y - w/2, R2.hr, color=PURPLE, height=w, label="생성 90개 중 정답권 비율 (중앙값)")
for yy, r in zip(y, R2.itertuples()):
    if not np.isnan(r.pr): ax2.text(r.pr*100 + 1.6, yy + w/2, f"{r.pr*100:.0f}%", va="center", fontsize=9, color=INK2)
    if not np.isnan(r.hr): ax2.text(r.hr + 1.6, yy - w/2, f"{r.hr:.0f}%", va="center", fontsize=9, color=INK2)
ax2.set_yticks(y); ax2.set_yticklabels([]); ax2.set_xlim(0, 118)
bare(ax2, grid="x"); ax2.set_xticks([0, 25, 50, 75, 100])
ax2.legend(loc="lower right", frameon=False, fontsize=9)
ax2.set_title("같은 구간을 두 지표로 보면", fontsize=11.5, color=INK, fontweight="bold", loc="left", pad=30)
ax2.text(0, 1.035, "①은 주머니를 맞히고도 졌고, ④는 주머니부터 틀렸다",
         transform=ax2.transAxes, fontsize=9.3, color=INK2, va="bottom")
fig.text(.006, .014, "출처: CASP 공식 채점 + tables/F_choice_summary.csv, F_interactions.csv · "
         "L010552(판정 불가)는 ② 구간에 포함", fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .038, 1, 1]); fig.savefig(f"{FIG}/fig2_실패의_지형.png", dpi=190); plt.close(fig)

# ═══════════════ fig4 — 합의는 틀릴 때도 단단했다
fig, ax = plt.subplots(figsize=(9.6, 5.6))
d = cv.join(rmsd.rename("rmsd"), how="inner").dropna(subset=["dom_frac", "rmsd"])
for oc, col, lab in (("성공", GRAY, "성공 29개"), ("실패", ORANGE, "실패 51개")):
    g = d[d.outcome == oc]
    ax.scatter(g.dom_frac, g.rmsd, s=66, c=col, edgecolor="white", lw=1.1,
               zorder=4 if oc == "실패" else 3, label=lab)
for t in CASES:
    if t not in d.index: continue
    r = d.loc[t]
    ax.scatter([r.dom_frac], [r.rmsd], s=190, facecolor="none", edgecolor=BLUE, lw=2.3, zorder=6)
ANN = {"L010123": (-14, 18), "L010363": (14, -4), "L010738": (-16, -22),
       "L010322": (16, -16), "L011057": (-16, 14)}
for t, (dx, dy) in ANN.items():
    if t not in d.index: continue
    r = d.loc[t]
    ax.annotate(t, (r.dom_frac, r.rmsd), textcoords="offset points", xytext=(dx, dy),
                fontsize=9.3, color=BLUE, fontweight="bold", ha="left" if dx > 0 else "right",
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=1, shrinkB=10), zorder=7)
ax.axhline(2.5, color=INK2, ls="--", lw=1.2, zorder=2)
ax.text(21.2, 2.68, "성공선 2.5 Å", fontsize=8.8, color=INK2)
ax.set_yscale("log"); ax.set_ylim(.15, 60)
ax.set_yticks([0.2, 0.5, 1, 2.5, 5, 10, 25, 50])
ax.set_yticklabels(["0.2", "0.5", "1", "2.5", "5", "10", "25", "50"]); ax.minorticks_off()
ax.set_xlim(20, 104)
bare(ax, grid="both"); ax.grid(color=GRID, lw=.8)
ax.set_xlabel("90개 포즈 중 최다 포켓이 차지한 비율 (%) — 생성의 '합의'", fontsize=9.3, color=INK2)
ax.set_ylabel("우리 제출본의 공식 BiSyRMSD (Å, 로그)", fontsize=9.3, color=INK2)
ax.legend(loc="upper left", frameon=False, fontsize=9.3, ncol=2, bbox_to_anchor=(0, 1.0))
rho, pv = spearmanr(d.dom_frac, d.rmsd)
ax.set_title("합의는 틀릴 때도 단단했다", fontsize=13.5, color=INK, fontweight="bold", loc="left", pad=32)
ax.text(0, 1.028, f"포즈가 한 포켓에 몰릴수록 정답에 가까웠는가 — 아니다 (ρ = {rho:+.2f}, p = {pv:.2f}). "
        "오른쪽 위 = 모델이 확신하며 틀린 타겟", transform=ax.transAxes, fontsize=9.3, color=INK2, va="bottom")
fig.text(.006, .014, "출처: tables/L01_pocket_convergence.csv (03 폴더) + CASP 공식 채점 · "
         "파란 테두리 = 사례 5개", fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .035, 1, 1]); fig.savefig(f"{FIG}/fig4_합의는_틀릴때도_단단했다.png", dpi=190); plt.close(fig)

# ═══════════════ fig5 — 어디서 무너졌나
STEPS = [("주머니를 찾았나",          "공식 pocket_recall",     "official_pocket_recall"),
         ("접촉 residue 를 맞혔나",   "대리 정답과의 recall",    "recall"),
         ("포즈 전체의 품질",         "공식 lDDT-PLI",          "official_lddt_pli"),
         ("상호작용을 재현했나",       "공식 interaction_recall", "official_interaction_recall")]
V = pd.DataFrame([(a, b, float(si[c].median()), float(fi[c].median()),
                   mannwhitneyu(si[c].dropna(), fi[c].dropna()).pvalue)
                  for a, b, c in STEPS], columns=["lab", "src", "suc", "fail", "p"])
V["gap"] = V.suc - V.fail
V = V.sort_values("gap").reset_index(drop=True)

fig, ax = plt.subplots(figsize=(10.4, 5.0))
y = np.arange(len(V))[::-1]
for yy, r in zip(y, V.itertuples()):
    ax.plot([r.fail, r.suc], [yy, yy], color=GRID, lw=5, solid_capstyle="round", zorder=2)
    ax.scatter([r.fail], [yy], s=175, c=ORANGE, edgecolor="white", lw=1.8, zorder=5)
    ax.scatter([r.suc],  [yy], s=175, c=AQUA,   edgecolor="white", lw=1.8, zorder=5)
    ax.text(r.fail - .035, yy, f"{r.fail:.2f}", ha="right", va="center",
            fontsize=10.2, color=ORANGE, fontweight="bold")
    ax.text(r.suc + .035, yy, f"{r.suc:.2f}", ha="left", va="center",
            fontsize=10.2, color=AQUA, fontweight="bold")
    ax.text(1.17, yy, f"격차 {r.gap:+.2f}", ha="left", va="center", fontsize=9.6,
            color=INK if r.gap > .3 else INK2, fontweight="bold" if r.gap > .3 else "normal")
    ax.text(1.40, yy, ("p < 0.0001" if r.p < 1e-4 else f"p = {r.p:.3f}"),
            ha="left", va="center", fontsize=8.8, color=INK2)
ax.set_yticks(y)
ax.set_yticklabels([f"{r.lab}\n{r.src}" for r in V.itertuples()], fontsize=10, color=INK)
ax.set_xlim(-.18, 1.62); ax.set_xticks([0, .25, .5, .75, 1.0])
ax.set_ylim(-.65, len(V) - .35)
bare(ax, grid="x")
ax.spines["bottom"].set_bounds(0, 1)
h = [plt.Line2D([], [], marker="o", ls="", ms=11, mfc=AQUA, mec="white", label="성공 29개 (중앙값)"),
     plt.Line2D([], [], marker="o", ls="", ms=11, mfc=ORANGE, mec="white", label="실패 50개 (중앙값)")]
ax.legend(handles=h, loc="lower left", frameon=False, fontsize=9.6, ncol=2,
          bbox_to_anchor=(-.02, -.19))
ax.set_title("어디서 무너졌나 — 주머니가 아니라 상호작용에서 갈렸다", fontsize=13.5,
             color=INK, fontweight="bold", loc="left", pad=32)
ax.text(0, 1.035, "위로 갈수록 성공과 실패의 차이가 작다. 주머니와 접촉 residue 는 거의 같고, "
        "상호작용에서 완전히 벌어진다", transform=ax.transAxes, fontsize=9.3, color=INK2, va="bottom")
fig.text(.006, .014, "출처: tables/F_interactions.csv + 03 폴더 tables/S_interactions.csv · "
         "p 는 Mann-Whitney · 실패 50개 = 51개 중 대리 정답 비교에 성공한 것",
         fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .038, 1, 1]); fig.savefig(f"{FIG}/fig5_어디서_무너졌나.png", dpi=190); plt.close(fig)

print("saved fig2, fig4, fig5")
print(R2.to_string())
print(V.to_string())
