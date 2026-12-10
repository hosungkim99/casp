#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""PyMOL 렌더 위에 한글 주석을 올려 그림 1을 완성한다."""
import numpy as np
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import os

R = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D = f"{R}/CASP_presentation/03_성공사례/figures"
F = os.environ.get("KO_FONT", f"{R}/presentation/fonts/NanumGothic.ttf")
font_manager.fontManager.addfont(F)
KO = font_manager.FontProperties(fname=F).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False})
INK, INK2, GRAY = "#191919", "#666666", "#b4b4b4"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"

img = Image.open(f"{D}/_fig1_raw.png").convert("RGB")
a = np.array(img)
nz = np.where((a < 245).any(2))
y0, y1, x0, x1 = nz[0].min()-20, nz[0].max()+20, nz[1].min()-20, nz[1].max()+20
y0, x0 = max(0, y0), max(0, x0)
crop = img.crop((x0, y0, x1, y1))
# 주석이 들어갈 여백을 흰색으로 덧댄다
PL, PR, PT, PB = 310, 430, 150, 180
canvas = Image.new("RGB", (crop.size[0]+PL+PR, crop.size[1]+PT+PB), "white")
canvas.paste(crop, (PL, PT))
W, H = canvas.size
SITES = {"exo": (916-x0+PL, 657-y0+PT), "second": (697-x0+PL, 893-y0+PT),
         "zn": (1089-x0+PL, 776-y0+PT)}

fig = plt.figure(figsize=(W/150, H/150))
ax = fig.add_axes([0, 0, 1, 1])
ax.imshow(canvas); ax.axis("off"); ax.set_xlim(0, W); ax.set_ylim(H, 0)

def ann(key, text, dx, dy, col):
    x, y = SITES[key]
    ax.annotate(text, (x, y), xytext=(x+dx, y+dy), fontsize=11.5, color=col,
                fontweight="bold", ha="left" if dx > 0 else "right",
                va="center", linespacing=1.45,
                arrowprops=dict(arrowstyle="-", color=col, lw=1.6,
                                shrinkA=0, shrinkB=26, alpha=.85))

ann("exo", "① 합의 결합자리\n   (allosteric exosite)\n성공 29개가 전부 여기로 모였다\nTYR232·ASN257·LYS259\nALA260·TYR263·TYR268",
    330, -300, ORANGE)
ann("second", "② 2차 포켓 — multi-copy의 두 번째 copy\nTYR106·PRO109·PHE110·TRP273·MET308",
    -330, 240, AQUA)
ann("zn", "③ 아연 활성부위 (HExxH)\n①에서 약 24 Å 떨어져 있다",
    190, 215, "#8a4fd0")

fig.text(.010, .985, "성공은 모두 한 자리에서 났다", fontsize=19, color=INK,
         fontweight="bold", va="top")
fig.text(.010, .950,
         "우리가 제출한 성공 29개 타겟의 리간드 전부를 한 단백질 위에 겹친 것. "
         "주황 = 리간드, 회색 = BFT1, 보라 구 = 아연.",
         fontsize=10.5, color=INK2, va="top")
fig.text(.010, .018,
         "출처: targets/L01/binders/stage2_submit_final/ (우리 제출본 80개 중 성공 29개) · "
         "모든 구조를 L011043 단백질 Cα 기준으로 중첩",
         fontsize=8, color=INK2)
fig.savefig(f"{D}/fig1_성공은_한자리.png", dpi=150, facecolor="white")
print("saved", f"{D}/fig1_성공은_한자리.png", crop.size)
