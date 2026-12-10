#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""사례 5개 구조 패널 → 한글 주석이 붙은 3x2 그림."""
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
INK, INK2, GRID = "#191919", "#666666", "#e8e8e8"
ORANGE, BLUE, AQUA = "#f47230", "#6a7ae0", "#00b894"

PANELS = [
    ("L010322", "① 눈금 하나 차이로 떨어졌다",
     "grade 1 · 2.58 Å — 성공선이 2.5 Å 이다\n"
     "90개 중 46개가 정답권, 최선은 0.61 Å\n"
     "42팀 중 27팀 성공 — 80개 중 우리만 놓친 유일한 타겟"),
    ("L010738", "② 주머니는 완벽했고 자세만 어긋났다",
     "grade 1 · 6.67 Å · pocket_recall 1.00 · 접촉 recall 1.00\n"
     "90개 전부가 같은 포켓(수렴도 100%)\n"
     "그런데 정답권은 1개뿐, 그마저 우리 순위 90위(꼴찌)"),
    ("L011057", "③ 1등 팀과 같은 자리에서 함께 틀렸다",
     "grade 1 · 3.24 Å — 그런데 대리 정답 대비로는 1.13 Å\n"
     "대리 정답(1등 팀) 자체가 정답에서 2.18 Å 떨어져 있다\n"
     "90개 중 32개가 '정답권', 최선 0.34 Å — 전부 대리 기준"),
    ("L010123", "④ 정답을 만들어 놓고 29 Å 떨어진 곳에 제출했다",
     "grade 0 · 29.51 Å · pocket_recall 0.00\n"
     "90개 중 2개가 1.72 Å — 둘 다 Protenix2, 우리 순위 60위\n"
     "합의 포켓(57/90)이 가리킨 곳은 틀린 주머니였다"),
    ("L010363", "⑤ 유일한 진짜 생성 실패",
     "grade 0 · 28.71 Å · pocket_recall 0.00\n"
     "90개 중 89개(98.9%)가 같은 틀린 주머니로 갔다\n"
     "가장 가까운 포즈도 6.91 Å — 만들어낸 적이 없다"),
]


def crop(path, m=10, inset=4):
    im = Image.open(path).convert("RGB")
    W, H = im.size
    im = im.crop((inset, inset, W - inset, H - inset))
    a = np.array(im); nz = np.where((a < 244).any(2))
    return im.crop((max(0, nz[1].min() - m), max(0, nz[0].min() - m),
                    min(a.shape[1], nz[1].max() + m), min(a.shape[0], nz[0].max() + m)))


COLW, GAPX = 0.313, 0.012
ROW = {0: dict(h_title=.877, h_body=.849, p_bot=.520),
       1: dict(h_title=.455, h_body=.427, p_bot=.098)}
fig = plt.figure(figsize=(17.6, 9.7))
for k, (t, title, body) in enumerate(PANELS):
    r, c = divmod(k, 3)
    y = ROW[r]; bx = 0.011 + c * (COLW + GAPX)
    ax = fig.add_axes([bx, y["p_bot"], COLW, 0.318])
    ax.imshow(crop(f"{D}/_c_{t}.png")); ax.axis("off")
    fig.text(bx, y["h_title"], title, fontsize=12.6, color=INK, fontweight="bold", va="top")
    fig.text(bx, y["h_body"], f"{t}\n{body}", fontsize=9.3, color=INK2, va="top",
             linespacing=1.62)

# 여섯 번째 칸 — 범례와 읽는 법
bx = 0.011 + 2 * (COLW + GAPX)
ax = fig.add_axes([bx, ROW[1]["p_bot"], COLW, 0.318]); ax.axis("off")
ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.add_patch(plt.Rectangle((0, 0), 1, 1, fc="#fafafa", ec=GRID, lw=1.2))
items = [(ORANGE, "우리가 제출한 포즈"), (BLUE, "대리 정답 — 그 타겟에서\n가장 좋은 점수를 받은 팀의 제출본"),
         ("#86c98a", "결합자리 residue"), ("#9b30d0", "촉매 아연 (구)")]
yy = .88
for col, lab in items:
    ax.plot([.07], [yy], marker="s", ms=13, color=col, clip_on=False)
    ax.text(.14, yy, lab, fontsize=10, color=INK, va="center", linespacing=1.5)
    yy -= .145 if "\n" not in lab else .185
ax.text(.07, .30, "위 줄 ①②③ — 주머니는 맞고 자세에서 졌다\n"
                  "아래 줄 ④⑤ — 주머니 자체를 틀렸다",
        fontsize=10.2, color=INK, va="top", linespacing=1.75, fontweight="bold")
ax.text(.07, .12, "모든 구조는 우리 제출본과 상대 제출본을\n결합부위 Cα 로 중첩한 것이다.",
        fontsize=9, color=INK2, va="top", linespacing=1.6)

fig.text(0.011, 0.980, "틀린 다섯 가지 방식", fontsize=21, color=INK, fontweight="bold", va="top")
fig.text(0.011, 0.944,
         "①②③ 은 같은 주머니 안에서 자세가 어긋난 경우, ④⑤ 는 주머니를 통째로 틀린 경우다. "
         "④⑤ 패널은 단백질 전체가 보이도록 넓게 잡았다.",
         fontsize=10.6, color=INK2, va="top")
fig.text(0.011, 0.012,
         "출처: targets/L01/binders/stage2_submit_final/ (우리) · targets/L01/L01_results/ (타 그룹) · "
         "점수는 CASP17 공식 ligand_all_pose_scores.csv · 생성 통계는 tables/F_choice_summary.csv",
         fontsize=8.2, color=INK2)
fig.savefig(f"{D}/fig3_사례5개.png", dpi=150, facecolor="white")
print("saved fig3_사례5개.png")
