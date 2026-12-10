#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""03 폴더 분석 차트 3종."""
import os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

R = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D = f"{R}/CASP_presentation/03_성공사례"
FIG, TAB = f"{D}/figures", f"{D}/tables"
F = os.environ.get("KO_FONT", f"{R}/presentation/fonts/NanumGothic.ttf")
font_manager.fontManager.addfont(F)
KO = font_manager.FontProperties(fname=F).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False,
                     "figure.facecolor": "white", "axes.facecolor": "white"})
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID, GRAY = "#191919", "#666666", "#e8e8e8", "#b4b4b4"

def bare(ax, grid="y"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8.8, length=3)
    if grid: ax.grid(axis=grid, color=GRID, lw=.8); ax.set_axisbelow(True)

rb = pd.read_csv(f"{TAB}/S_random_baseline.csv").set_index("target")
rel = rb[(rb.rel) & (rb.nc == 1)]
S = rel[rel.kind == "성공"]; Fl = rel[rel.kind == "실패"]
scs = pd.read_csv(f"{TAB}/S_choice_summary.csv").set_index("target")
cases = ["L011177", "L011043", "L010210", "L011160"]

# ═══════════════ 1. 성공과 실패를 가른 것
fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.5), gridspec_kw=dict(width_ratios=[1, 1.05]))
ax = axes[0]
rng = np.random.default_rng(1)
for i, (g, lab, col) in enumerate([(S, f"성공 ({len(S)})", BLUE), (Fl, f"실패 ({len(Fl)})", ORANGE)]):
    y = 100*g.p_rand.values
    ax.scatter(np.full(len(y), i) + rng.normal(0, .055, len(y)), y, s=62, c=col,
               edgecolor="white", lw=1.1, zorder=4)
    ax.plot([i-.26, i+.26], [np.median(y)]*2, color=col, lw=3, zorder=5)
    ax.text(i, -9, f"중앙값 {np.median(y):.0f}%", ha="center", fontsize=9.6,
            color=col, fontweight="bold")
ax.set_xticks([0, 1]); ax.set_xticklabels([f"성공 ({len(S)})", f"실패 ({len(Fl)})"], fontsize=10.5, color=INK)
ax.set_ylim(-14, 105); ax.set_ylabel("합의 포켓 안 포즈 중 정답권 비율 (%)", fontsize=9.3, color=INK2)
bare(ax)
p = mannwhitneyu(S.p_rand, Fl.p_rand).pvalue
ax.set_title(f"성패를 가른 것은 생성이었다   (p = {p:.4f})", fontsize=12, color=INK,
             fontweight="bold", loc="left", pad=12)

ax = axes[1]
items = [("무작위로 골랐다면 (합의 포켓 안)", rel.p_rand.sum(), GRAY),
         ("우리가 실제로 고른 결과", int(rel.hit.sum()), ORANGE),
         ("오라클 — 90개 중 최선", len(rel), BLUE)]
y = np.arange(len(items))[::-1]
for yy, (lab, v, col) in zip(y, items):
    ax.barh(yy, v, height=.5, color=col, zorder=3)
    ax.text(v+.3, yy, f"{v:.1f}/{len(rel)}" if isinstance(v, float) else f"{v}/{len(rel)}",
            va="center", fontsize=10, color=INK, fontweight="bold")
ax.set_yticks(y); ax.set_yticklabels([i[0] for i in items], fontsize=10.2, color=INK)
ax.set_xlim(0, len(rel)+3.5); bare(ax, grid="x")
ax.set_xlabel("대리 정답 2.5 Å 이내를 고른 타겟 수", fontsize=9.3, color=INK2)
ax.set_title("선택이 보탠 몫은 작다  (우리 14 대 무작위 11.0, p = 0.083)",
             fontsize=12, color=INK, fontweight="bold", loc="left", pad=12)
fig.text(.006, .015, "정답권 = 대리 정답(그 타겟 1등 팀의 제출 구조)과 BiSyRMSD ≤ 2.5 Å · "
         "1 copy이면서 대리 정답이 신뢰 가능한 21개 타겟(성공 12 · 실패 9) · "
         "출처: tables/S_random_baseline.csv", fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .035, 1, 1]); fig.savefig(f"{FIG}/fig3_성패를_가른것.png", dpi=190); plt.close(fig)

# ═══════════════ 2. 무엇이 성패를 갈랐나 — p값
P = pd.read_csv(f"{TAB}/L01_ligand_properties.csv").set_index("target")
rows = []
for c, lab in [("heavy","리간드 중원자 수"),("rotb","회전 가능 결합 수"),("arom","방향족 고리 수"),
               ("hbd","수소결합 공여"),("hba","수소결합 수용"),("tpsa","TPSA (극성 표면적)"),
               ("logp","logP (소수성)"),("fsp3","Fsp3 (입체 비율)"),("mw","분자량"),
               ("n_copies","리간드 copy 수"),("glddt","단백질 global lDDT"),("tm","단백질 TM-score"),
               ("lp","포켓 lDDT-LP"),("bb","단백질 BB-RMSD")]:
    a = P[P.outcome=="성공"][c].dropna(); b = P[P.outcome=="실패"][c].dropna()
    rows.append((lab, mannwhitneyu(a, b).pvalue))
rows.append(("★ 생성 포즈 적중률", mannwhitneyu(S.p_rand, Fl.p_rand).pvalue))
rows.sort(key=lambda r: -r[1])
fig, ax = plt.subplots(figsize=(9.4, 5.2))
y = np.arange(len(rows))
for i, (lab, pv) in enumerate(rows):
    sig = pv < .05
    ax.plot([pv, 1.3], [i, i], color=GRID, lw=1, zorder=1)
    ax.scatter([pv], [i], s=110 if sig else 62, c=ORANGE if sig else GRAY,
               edgecolor="white", lw=1.2, zorder=4)
ax.axvline(.05, color=INK2, ls="--", lw=1.2, zorder=2)
ax.text(.052, len(rows)-.4, "p = 0.05", fontsize=8.6, color=INK2)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=9.8, color=INK)
for t, (lab, pv) in zip(ax.get_yticklabels(), rows):
    if pv < .05: t.set_fontweight("bold"); t.set_color(INK)
ax.set_xscale("log"); ax.set_xlim(1e-4, 1.8); ax.set_ylim(-.7, len(rows)-.3)
ax.set_xticks([1e-4, 1e-3, 1e-2, 1e-1, 1])
ax.set_xticklabels(["0.0001", "0.001", "0.01", "0.1", "1"])
ax.minorticks_off()
bare(ax, grid="x")
ax.set_xlabel("성공 29개와 실패 51개의 차이 — Mann-Whitney p값 (로그)", fontsize=9.3, color=INK2)
ax.set_title("성패를 가른 지표는 단 하나였다", fontsize=13, color=INK, fontweight="bold", loc="left", pad=32)
ax.text(0, 1.022, "리간드의 성질도, 단백질 구조의 정확도도, copy 수도 성공과 실패를 가르지 못했다",
        transform=ax.transAxes, fontsize=9.3, color=INK2, va="bottom")
fig.text(.006, .012, "출처: tables/L01_ligand_properties.csv (RDKit 계산 + CASP 공식 단백질 지표) · "
         "적중률만 신뢰 21개 타겟(합의 포켓 기준), 나머지는 80개 전체", fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .03, 1, 1]); fig.savefig(f"{FIG}/fig4_무엇이_갈랐나.png", dpi=190); plt.close(fig)

# ═══════════════ 3. 어려운 타겟일수록 생성도 어려웠다
fig, ax = plt.subplots(figsize=(9.4, 5.4))
ax.scatter(scs.teams_any, scs.hit_rate, s=70, c=BLUE, edgecolor="white", lw=1.2, zorder=4)
for t in cases:
    r = scs.loc[t]
    ax.scatter([r.teams_any], [r.hit_rate], s=190, facecolor="none",
               edgecolor=ORANGE, lw=2.4, zorder=5)
ann = {"L011177": (14, 22), "L011043": (14, -24), "L010210": (12, 20), "L011160": (12, 20)}
for t, (dx, dy) in ann.items():
    r = scs.loc[t]
    ax.annotate(t, (r.teams_any, r.hit_rate), textcoords="offset points", xytext=(dx, dy),
                fontsize=9.4, color=ORANGE, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=ORANGE, lw=1, shrinkB=10), zorder=6)
for t, (dx, dy) in {"L010702": (17, 2), "L010553": (11, -3)}.items():
    r = scs.loc[t]
    ax.annotate(t, (r.teams_any, r.hit_rate), textcoords="offset points", xytext=(dx, dy),
                fontsize=8.8, color=INK2,
                arrowprops=dict(arrowstyle="-", color=GRAY, lw=.9, shrinkB=8), zorder=6)
ax.axhline(scs.hit_rate.median(), color=GRAY, ls="--", lw=1.2, zorder=2)
ax.text(0.5, scs.hit_rate.median()+2.2, f"성공 29개 중앙값 {scs.hit_rate.median():.0f}%",
        ha="left", fontsize=8.6, color=INK2)
bare(ax, grid="both"); ax.grid(color=GRID, lw=.8)
ax.set_xlabel("주 결합자리를 맞힌 팀 수 (42팀 중)", fontsize=9.3, color=INK2)
ax.set_ylabel("생성 포즈 90개 중 정답권 비율 (%)", fontsize=9.3, color=INK2)
ax.set_xlim(-1, 42); ax.set_ylim(-4, 106)
ax.set_title("'어려운 타겟'의 정체 — 생성이 안 되는 타겟이다", fontsize=13, color=INK,
             fontweight="bold", loc="left", pad=32)
ax.text(0, 1.022, "성공 29개. 맞힌 팀이 적은 타겟일수록 우리 생성 포즈도 덜 맞았다 (ρ = +0.66, p = 0.0001). "
        "주황 테두리 = 사례 4개, 회색 라벨 = 양 극단", transform=ax.transAxes, fontsize=9.3, color=INK2, va="bottom")
fig.text(.006, .012, "정답권 = 대리 정답(그 타겟 1등 팀의 제출 구조)과 BiSyRMSD \u2264 2.5 Å · "
         "출처: tables/S_choice_summary.csv", fontsize=7.8, color=INK2)
fig.tight_layout(rect=[0, .03, 1, 1]); fig.savefig(f"{FIG}/fig5_난이도의_정체.png", dpi=190); plt.close(fig)
print("saved 3 charts")
