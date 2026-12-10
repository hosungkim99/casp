#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""사례 4개 구조 패널 → 한글 주석이 붙은 2x2 그림."""
import numpy as np
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import os

R = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
D = f"{R}/CASP_presentation/03_성공사례/figures"
F = os.environ.get("KO_FONT", f"{R}/presentation/fonts/NanumGothic.ttf")
font_manager.fontManager.addfont(F)
KO = font_manager.FontProperties(fname=F).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False})
INK, INK2 = "#191919", "#666666"
ORANGE, BLUE, RED, GREEN, PURPLE = "#f47230", "#6a7ae0", "#b22222", "#86c98a", "#9b30d0"

PANELS = [
    ("L011177", "① 42팀 중 우리만 맞힌 타겟",
     "exosite copy  grade 3 · 1.00 Å · lDDT-PLI 0.833\n"
     "아연 쪽 copy  grade 0 · 18.12 Å  ← 여기는 틀렸다",
     "주황 = 맞힌 copy    빨강 = 틀린 copy    보라 구 = 아연"),
    ("L011160", "④ multi-copy 두 자리를 모두 맞힌 유일한 타겟",
     "copy 1  grade 3 · 1.02 Å      copy 2  grade 2 · 1.37 Å\n"
     "두 copy를 서로 다른 포켓에 정확히 배치했다",
     "주황 = 우리 제출    파랑 = 대리 정답(1등 팀)"),
    ("L011043", "② 42팀 중 5팀만 푼 타겟",
     "grade 2 · 1.77 Å · lDDT-PLI 0.715\n"
     "interaction recall 1.0 — 접촉까지 재현했다",
     "주황 = 우리 제출    파랑 = 대리 정답(1등 팀)"),
    ("L010210", "③ 42팀 중 6팀만 푼 타겟",
     "grade 2 · 2.31 Å · lDDT-PLI 0.623\n"
     "성공 29개 중 가장 큰 리간드(중원자 22)",
     "주황 = 우리 제출    파랑 = 대리 정답(1등 팀)"),
]


def crop(path, m=12, inset=4):
    im = Image.open(path).convert("RGB")
    W, H = im.size
    im = im.crop((inset, inset, W-inset, H-inset))     # 레이트레이스 테두리 제거
    a = np.array(im); nz = np.where((a < 244).any(2))
    return im.crop((max(0, nz[1].min()-m), max(0, nz[0].min()-m),
                    min(a.shape[1], nz[1].max()+m), min(a.shape[0], nz[0].max()+m)))


ROW = {0: dict(h_title=.912, h_body=.889, p_bot=.525, leg=.513),
       1: dict(h_title=.452, h_body=.429, p_bot=.065, leg=.053)}
fig = plt.figure(figsize=(14.6, 12.8))
for k, (t, title, body, leg) in enumerate(PANELS):
    r, c = divmod(k, 2)
    y = ROW[r]
    bx = 0.012 + c*0.497
    ax = fig.add_axes([bx, y["p_bot"], 0.476, 0.345])
    ax.imshow(crop(f"{D}/_c_{t}.png")); ax.axis("off")
    fig.text(bx, y["h_title"], title, fontsize=13.5, color=INK,
             fontweight="bold", va="top")
    fig.text(bx, y["h_body"], f"{t}    {body}", fontsize=9.8, color=INK2,
             va="top", linespacing=1.55)
    fig.text(bx, y["leg"], leg, fontsize=8.8, color=INK2, va="top")

fig.text(0.012, 0.988, "맞힌 네 가지 방식", fontsize=20, color=INK,
         fontweight="bold", va="top")
fig.text(0.012, 0.959,
         "회색 = BFT1 단백질, 연두 = 결합자리 residue. 모든 구조는 우리 제출본과 1등 팀 제출본을 "
         "결합부위 Cα로 중첩한 것이다.", fontsize=10.3, color=INK2, va="top")
fig.text(0.012, 0.008,
         "출처: targets/L01/binders/stage2_submit_final/ (우리) · targets/L01/L01_results/ (타 그룹) · "
         "점수는 CASP17 공식 ligand_all_pose_scores.csv", fontsize=8, color=INK2)
fig.savefig(f"{D}/fig2_사례4개.png", dpi=150, facecolor="white")
print("saved fig2_사례4개.png")
