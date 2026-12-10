#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""PyMOL 두 패널을 나란히 놓고 한글 주석을 올려 그림 1을 완성한다."""
import json
import numpy as np
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import os

R = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D = f"{R}/CASP_presentation/04_실패사례/figures"
F = os.environ.get("KO_FONT", f"{R}/presentation/fonts/NanumGothic.ttf")
font_manager.fontManager.addfont(F)
KO = font_manager.FontProperties(fname=F).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False})
INK, INK2, GRAY, GRID = "#191919", "#666666", "#b4b4b4", "#e8e8e8"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"

A = Image.open(f"{D}/_fig1_a.png").convert("RGB")
B = Image.open(f"{D}/_fig1_b.png").convert("RGB")
M = Image.open(f"{D}/_fig1_marks.png").convert("RGB")

# 두 패널 공통 bbox (단백질 외곽) — 같은 시점이므로 A 기준으로 잡아도 동일
a = np.array(A)[4:-4, 4:-4]
nz = np.where((a < 244).any(2))
y0, y1 = max(0, nz[0].min() + 4 - 14), min(A.size[1], nz[0].max() + 4 + 14)
x0, x1 = max(0, nz[1].min() + 4 - 14), min(A.size[0], nz[1].max() + 4 + 14)
A, B = A.crop((x0, y0, x1, y1)), B.crop((x0, y0, x1, y1))

# 마커 픽셀 위치 (순색 구)
m = np.array(M).astype(int)
def mark(rgb):
    d = np.abs(m - np.array(rgb) * 255).sum(2)
    yy, xx = np.where(d < 260)          # PyMOL 조명 때문에 순색이 아니다
    return (float(xx.mean()) - x0, float(yy.mean()) - y0) if len(xx) else None
SITE = {"exo": mark((1, 0, 0)), "abox": mark((0, 1, 0)), "zn": mark((0, 0, 1))}

PW, PH = A.size
PAD_T, PAD_B, GAPX, PAD_L, PAD_R = 118, 86, 34, 26, 26
W = PAD_L + PW * 2 + GAPX + PAD_R
H = PAD_T + PH + PAD_B
canvas = Image.new("RGB", (W, H), "white")
canvas.paste(A, (PAD_L, PAD_T))
canvas.paste(B, (PAD_L + PW + GAPX, PAD_T))

fig = plt.figure(figsize=(W / 165, H / 165))
ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(canvas); ax.axis("off")
ax.set_xlim(0, W); ax.set_ylim(H, 0)

OFF = {"A": PAD_L, "B": PAD_L + PW + GAPX}
def ann(panel, key, text, dx, dy, col, size=11.2):
    if SITE[key] is None: return
    x, y = SITE[key]; x += OFF[panel]
    ax.annotate(text, (x, y), xytext=(x + dx, y + dy), fontsize=size, color=col,
                fontweight="bold", ha="left" if dx > 0 else "right", va="center",
                linespacing=1.45,
                arrowprops=dict(arrowstyle="-", color=col, lw=1.5, shrinkA=0,
                                shrinkB=24, alpha=.85))

# 패널 제목
ax.text(OFF["A"], 42, "A.  우리가 고른 자리", fontsize=15, color=INK, fontweight="bold", va="center")
ax.text(OFF["A"], 76, "copy 가 하나뿐인 타겟 36개 — 36번 중 34번이 같은 주머니였다",
        fontsize=10.4, color=INK2, va="center")
ax.text(OFF["B"], 42, "B.  정답이 있던 자리", fontsize=15, color=INK, fontweight="bold", va="center")
ax.text(OFF["B"], 76, "그중 주머니 자체를 틀린 6개 (공식 pocket_recall = 0) 의 대리 정답",
        fontsize=10.4, color=INK2, va="center")

ann("A", "exo", "합의 결합자리 (exosite)\n36번 중 34번", 232, -196, ORANGE, 12)
ann("A", "zn",  "아연 활성부위로 간 1개\n(L010621)", 150, 150, "#8a4fd0", 10.2)
ann("B", "abox", "2차 포켓 — 방향족 상자\nL010123 · L010363", -210, 190, AQUA, 11)
ann("B", "exo",  "A 패널의 그 주머니 —\n여기엔 아무것도 없다", -250, -192, GRAY, 10.8)

# 아래 캡션
ax.text(PAD_L, H - 50,
        "주황 = 우리 제출 포즈 · 파랑 = 대리 정답 · 보라 구 = 촉매 아연 · "
        "하늘색 잔기 = exosite · 연두색 잔기 = 2차 포켓",
        fontsize=9.6, color=INK2, va="center")
ax.text(PAD_L, H - 24,
        "두 패널은 같은 단백질·같은 시점이다. 6개 타겟에서 우리 포즈와 정답의 거리는 27~36 Å — "
        "단백질의 반대편이다.   출처: tables/F_site_census.csv, F_interactions.csv",
        fontsize=9.6, color=INK2, va="center")

fig.savefig(f"{D}/fig1_우리는_늘_같은_자리.png", dpi=165)
print("저장: figures/fig1_우리는_늘_같은_자리.png", canvas.size)
