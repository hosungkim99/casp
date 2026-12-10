#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
CASP17 Pharma 리더보드 재현 (L01만 / L02만 / Pharma 합산)

입력: presentation/data_official/ligand_all_pose_scores.csv  (CASP 공식)
출력: CASP_presentation/01_문제정의_성적/{figures,tables}/

공식 산출식 (역산·검증 완료, 42개 그룹 전부 공식값과 일치):
  타겟 점수 = (copy별 점수 합) / 공식 copy 수      <- 빠진 copy = 0점
  그룹 점수 = 타겟 점수의 평균                      <- 빠진 타겟 = 0점
  Z-score   = 타겟별 2-pass z (z<-2 제외 후 재추정), -2로 floor, 합
"""
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, Rectangle

# ---------------------------------------------------------------- 경로
ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
SRC = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"
OUT = f"{ROOT}/CASP_presentation/01_문제정의_성적"
FIG = f"{OUT}/figures"
TAB = f"{OUT}/tables"
FONT = os.environ.get("KO_FONT", f"{ROOT}/presentation/fonts/NanumGothic.ttf")

for d in (FIG, TAB):
    os.makedirs(d, exist_ok=True)

font_manager.fontManager.addfont(FONT)
KO = font_manager.FontProperties(fname=FONT).get_name()
plt.rcParams["font.family"] = KO
plt.rcParams["axes.unicode_minus"] = False

# ---------------------------------------------------------------- 색 (dataviz skill 검증 통과)
BLUE = "#257de0"      # 그 외 그룹
ORANGE = "#f47230"    # 우리 팀 (077)
INK = "#191919"
INK2 = "#666666"
GRID = "#e8e8e8"
OURS = "077"

# 그룹 이름: CASP 공식 리더보드 페이지에서 읽음 (상위 17개는 사용자 제공 스크린샷으로 교차 확인)
NAMES = {
    "759": "LSBI_KUCM", "077": "RESIDUDES-X", "768": "SNU-CHEM", "305": "zax",
    "261": "nanobot", "531": "MULTICOM_Ligand", "172": "eightmm", "566": "CoDock",
    "588": "Zou", "468": "luoshu_server", "658": "ClusPro", "580": "luoshu",
    "552": "AlphaMembrane", "231": "kozakovvajda", "129": "LCDD", "633": "camel2000",
    "439": "bianque", "680": "mttsukuba", "403": "MULTICOM_AI", "260": "MULTICOM",
    "198": "LCBio", "613": "Venclovas", "697": "Zheng-Server", "578": "HarinaFold",
    "350": "KiharaLab", "522": "WServer", "603": "WUYUN", "458": "Zou_frag",
    "028": "MULTICOM_human", "877": "Zheng-LIG", "791": "Zheng-LIG-exp", "024": "Zheng",
    "755": "MULTICOM_Agent", "078": "MULTICOM_ML", "673": "Bryant", "137": "Yang",
    "426": "SystemsCBLab", "808": "PEZYFoldings", "449": "NRC", "223": "haiping",
    "148": "SRD-Protein", "157": "IPM_Master_Core",
}
SERVER = {"077", "531", "468", "552", "439", "403", "697", "522", "877", "755", "078"}

# ---------------------------------------------------------------- 데이터
df = pd.read_csv(SRC, dtype={"group_id": str})
df = df[df["assessment"].str.match(r"^L0[12]")].copy()

# 타겟별 공식 copy 수 = 어느 그룹이든 제출한 최대 copy 수
#   (공식 L01.smiles.stage2.csv의 stoichiometry와 80개 타겟 전부 일치함을 확인)
n_rows = df.groupby(["assessment", "group_id"]).size()
copies = n_rows.groupby("assessment").max().rename("n_copies")

agg = df.groupby(["assessment", "group_id"])[["pose_grade", "lddt_pli"]].sum()
agg = agg.join(copies, on="assessment")
agg["grade"] = agg["pose_grade"] / agg["n_copies"]
agg["pli"] = agg["lddt_pli"] / agg["n_copies"]

targets = {
    "L01": sorted(t for t in copies.index if t.startswith("L01")),
    "L02": sorted(t for t in copies.index if t.startswith("L02")),
}
targets["pharma"] = targets["L01"] + targets["L02"]
groups = sorted(df["group_id"].unique())


def mean_metric(tlist, col):
    """빠진 타겟 = 0점으로 보고 평균."""
    sub = agg.loc[agg.index.get_level_values(0).isin(tlist), col]
    piv = sub.unstack(0).reindex(index=groups, columns=tlist)
    return piv.fillna(0.0).mean(axis=1)


def zsum(tlist):
    """타겟별 2-pass z-score(lDDT-PLI), -2 floor, 합. 공식값과 소수 3자리까지 일치 확인."""
    piv = agg.loc[agg.index.get_level_values(0).isin(tlist), "pli"].unstack(0)
    piv = piv.reindex(index=groups, columns=tlist)
    total = pd.Series(0.0, index=groups)
    for t in tlist:
        x = piv[t]
        present = x.dropna()
        m, sd = present.mean(), present.std(ddof=0)
        keep = present[((present - m) / sd if sd > 0 else present * 0) >= -2]
        m2, sd2 = keep.mean(), keep.std(ddof=0)
        z = ((present - m2) / sd2) if sd2 > 0 else present * 0
        z = z.clip(lower=-2)
        total = total.add(z.reindex(groups).fillna(-2.0), fill_value=0)
    return total


def ranks(series, decimals):
    """공식과 동일: 반올림 값 기준, 동점은 같은 순위(min)."""
    return series.round(decimals).rank(ascending=False, method="min").astype(int)


# ---------------------------------------------------------------- 표
SUBSETS = [
    ("L01", "L01만", "L01 only (80 targets)"),
    ("L02", "L02만", "L02 only (29 targets)"),
    ("pharma", "Pharma 합산", "Pharma = L01 + L02 (109 targets)"),
]
METRICS = [
    ("grade", "Average grade (0-3)", 3),
    ("pli", "Average lDDT-PLI (0-1)", 3),
    ("z", "SUM Zscore (>-2.0)", 3),
]

master = []
tables = {}
for key, ko, en in SUBSETS:
    tl = targets[key]
    vals = {
        "grade": mean_metric(tl, "grade"),
        "pli": mean_metric(tl, "pli"),
        "z": zsum(tl),
    }
    t = pd.DataFrame({
        "GR code": groups,
        "GR name": [NAMES.get(g, f"G{g}") for g in groups],
        "server": ["s" if g in SERVER else "" for g in groups],
        "Targets Count": len(tl),
    })
    for mk, _, dec in METRICS:
        t[mk] = vals[mk].reindex(groups).values
        t[f"rank_{mk}"] = ranks(vals[mk], dec).reindex(groups).values
    t = t.sort_values("grade", ascending=False).reset_index(drop=True)
    t.insert(0, "#", range(1, len(t) + 1))
    tables[key] = t
    t.to_csv(f"{TAB}/leaderboard_{key}.csv", index=False, float_format="%.4f")
    m = t.assign(subset=key)
    master.append(m)

pd.concat(master).to_csv(f"{TAB}/leaderboard_all.csv", index=False, float_format="%.4f")

# 마크다운 표 — 공식 페이지의 3개 탭(지표)을 각각 재현
for key, ko, en in SUBSETS:
    for mk, mlabel, dec in METRICS:
        t = tables[key].sort_values(mk, ascending=False)
        lines = [f"# CASP17 Group performance (ligands) — {ko} · {mlabel}", "",
                 f"{en} · metric: {mlabel}", "",
                 f"| # | GR name | GR code | Targets Count | {mlabel} | Rank |",
                 "|---:|---|---:|---:|---:|---:|"]
        for i, (_, r) in enumerate(t.iterrows(), 1):
            code = f"{r['GR code']}{' s' if r['server'] else ''}"
            star = " **← 우리 팀**" if r["GR code"] == OURS else ""
            lines.append(f"| {i} | {r['GR name']}{star} | {code} | "
                         f"{r['Targets Count']} | {r[mk]:.{dec}f} | {r[f'rank_{mk}']} |")
        open(f"{TAB}/leaderboard_{key}_{mk}.md", "w").write("\n".join(lines) + "\n")

# ---------------------------------------------------------------- 그림
def draw(key, ko, en, mk, mlabel, dec, xlabel):
    """지표 하나에 대한 가로 막대그래프. 음수(Z-score)도 0 기준으로 양방향 처리."""
    t = tables[key].sort_values(mk, ascending=False)
    n = len(t)
    fig, ax = plt.subplots(figsize=(9.5, 0.26 * n + 1.9), dpi=200)

    y = np.arange(n)[::-1]
    vals = t[mk].values
    lo, hi = min(vals.min(), 0.0), max(vals.max(), 0.0)
    span = (hi - lo) or 1.0
    pad_l = span * (0.13 if lo < 0 else 0.0)
    pad_r = span * 0.13
    xlo, xhi = lo - pad_l, hi + pad_r
    bh = 0.62
    r = span * 0.004          # 데이터 끝 둥글기 (x축 데이터 단위)
    # FancyBboxPatch의 rounding_size는 x·y에 같은 값으로 적용되므로,
    # y 방향 반지름이 막대 두께를 넘지 않도록 mutation_aspect로 보정한다.
    aspect = (bh * 0.2) / r

    for yi, v, g in zip(y, vals, t["GR code"]):
        c = ORANGE if g == OURS else BLUE
        x0, x1 = min(0.0, v), max(0.0, v)
        w = x1 - x0
        if w > 2 * r:
            ax.add_patch(FancyBboxPatch((x0, yi - bh / 2), w, bh,
                                        boxstyle=f"round,pad=0,rounding_size={r}",
                                        mutation_aspect=aspect,
                                        linewidth=0, facecolor=c, zorder=3))
            # 0 기준선 쪽 끝은 각지게
            sq_x = x0 if v >= 0 else x1 - r
            ax.add_patch(Rectangle((sq_x, yi - bh / 2), r, bh,
                                   linewidth=0, facecolor=c, zorder=3))
        elif w > 0:
            ax.add_patch(Rectangle((x0, yi - bh / 2), w, bh,
                                   linewidth=0, facecolor=c, zorder=3))
        off = span * 0.012
        ax.text(v + off if v >= 0 else v - off, yi, f"{v:.{dec}f}",
                va="center", ha="left" if v >= 0 else "right",
                fontsize=7.2, color=INK if g == OURS else INK2,
                fontweight="bold" if g == OURS else "normal", zorder=4)

    labels = [f"G{row['GR code']} ({row['GR name']})" for _, row in t.iterrows()]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.2)
    for tick, g in zip(ax.get_yticklabels(), t["GR code"]):
        tick.set_color(INK if g == OURS else INK2)
        if g == OURS:
            tick.set_fontweight("bold")

    ax.set_xlim(xlo, xhi)
    ax.set_ylim(-0.9, n - 0.1)
    ax.xaxis.grid(True, color=GRID, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.yaxis.grid(False)
    if lo < 0:
        ax.axvline(0, color="#bbbbbb", linewidth=0.9, zorder=2)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(axis="x", colors=INK2, labelsize=7.5, length=0)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(xlabel, fontsize=8.5, color=INK2, labelpad=7)

    ax.set_title(f"CASP17 Group performance (ligands) — {ko} · {mlabel}",
                 fontsize=12, color=INK, fontweight="bold", loc="left", pad=22)
    ax.text(0, 1.012, f"{en} · 높을수록 좋음 · 우리 팀 G077 (RESIDUDES-X) 강조",
            transform=ax.transAxes, fontsize=8.2, color=INK2, va="bottom")

    h = [plt.Rectangle((0, 0), 1, 1, fc=ORANGE, ec="none"),
         plt.Rectangle((0, 0), 1, 1, fc=BLUE, ec="none")]
    ax.legend(h, ["우리 팀 (G077 RESIDUDES-X)", "그 외 그룹"],
              loc="lower right", frameon=False, fontsize=8, labelcolor=INK2,
              handlelength=1.1, handleheight=1.1, borderaxespad=0.6)

    note = ("출처: predictioncenter.org CASP17 ligand_all_pose_scores.csv에서 재계산 "
            "(공식 리더보드 42개 그룹 전부 일치). 점수 = copy 합 / 공식 copy 수, 빠진 copy·타겟은 0점.")
    if mk == "z":
        note += " Z-score: 타겟별 2-pass z, -2 floor 후 합산. 미제출 타겟은 -2."
    fig.text(0.005, 0.004, note, fontsize=6.3, color=INK2)
    fig.tight_layout(rect=(0, 0.018, 1, 1))
    p = f"{FIG}/leaderboard_{key}_{mk}.png"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


XLABEL = {   # 마이너스는 ASCII 하이픈 사용 (NanumGothic에 U+2212 글리프 없음)
    "grade": "Average pose grade (0-3)",
    "pli": "Average lDDT-PLI (0-1)",
    "z": "SUM Z-score (lDDT-PLI, -2 floor)",
}
paths = [draw(k, ko, en, mk, mlabel, dec, XLABEL[mk])
         for k, ko, en in SUBSETS for mk, mlabel, dec in METRICS]

# ---------------------------------------------------------------- 검증 출력
print("저장:")
for p in paths:
    print("  ", p)
print("\n077 요약")
for key, ko, _ in SUBSETS:
    t = tables[key].set_index("GR code")
    print(f"  {ko:12s} grade {t.loc[OURS,'grade']:.4f} ({t.loc[OURS,'rank_grade']}위) | "
          f"PLI {t.loc[OURS,'pli']:.4f} ({t.loc[OURS,'rank_pli']}위) | "
          f"Z {t.loc[OURS,'z']:.3f} ({t.loc[OURS,'rank_z']}위)")
print("\n공식 대조 (Pharma, 상위 5)")
print(tables["pharma"][["#", "GR name", "GR code", "grade", "rank_grade", "pli", "z"]].head(5).to_string(index=False))
