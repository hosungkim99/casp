#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""06 폴더 — 발표용 전체 파이프라인 도식 1장 (PNG + SVG).

mermaid 도식은 GitHub에서만 렌더링되므로, PPT에 넣을 수 있는 래스터/벡터 도식을 따로 만든다.
모든 수치는 파이프라인_정리.md 본문에서 확인된 값만 쓴다 (새로운 집계를 하지 않는다).
"""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib import font_manager

HERE = os.path.dirname(os.path.abspath(__file__))
OUT  = os.path.join(HERE, "..", "figures")
# 한글 폰트: 환경변수 KO_FONT 로 바꿀 수 있다.
F    = os.environ.get("KO_FONT", os.path.join(HERE, "..", "..", "..", "presentation", "fonts", "NanumGothic.ttf"))
font_manager.fontManager.addfont(F)
KO = font_manager.FontProperties(fname=F).get_name()
plt.rcParams.update({"font.family": [KO, "DejaVu Sans"], "axes.unicode_minus": False,
                     "figure.facecolor": "white", "axes.facecolor": "white"})

BLUE, ORANGE, PURPLE = "#257de0", "#f47230", "#8a4fd0"
INK, INK2, GRAY      = "#191919", "#666666", "#b4b4b4"
TINT = {BLUE: "#eef5fd", PURPLE: "#f4eefb", ORANGE: "#fef2ea"}

fig = plt.figure(figsize=(16, 9))
ax  = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

# ── 그리기 helper ────────────────────────────────────────────────────
def lay(x0, x1, n, gap=.020):
    """[x0,x1] 구간에 n개 박스를 균등 배치 → (left, width) 리스트"""
    w = (x1 - x0 - gap * (n - 1)) / n
    return [(x0 + i * (w + gap), w) for i in range(n)], w

def box(x, w, y, h, head, lines, color, head_size=12.4, line_size=10.3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.010",
                                fc=TINT[color], ec=color, lw=1.7, zorder=3))
    ax.text(x + w / 2, y + h - .030, head, ha="center", va="top", fontsize=head_size,
            color=INK, fontweight="bold", zorder=4)
    ax.text(x + w / 2, y + h - .030 - .041, "\n".join(lines), ha="center", va="top",
            fontsize=line_size, color=INK2, linespacing=1.58, zorder=4)

def arrow(p, q, color=GRAY, style="-|>", cs=None, lw=1.7):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=15, lw=lw,
                                 color=color, zorder=2, shrinkA=0, shrinkB=0,
                                 **({"connectionstyle": cs} if cs else {})))

def band(y, color, title, sub=None):
    ax.add_patch(FancyBboxPatch((.045, y - .004), .009, .030,
                                boxstyle="round,pad=0,rounding_size=0.004",
                                fc=color, ec="none", zorder=4))
    ax.text(.063, y + .011, title, ha="left", va="center", fontsize=14.6,
            color=INK, fontweight="bold")
    if sub:
        ax.text(.063, y - .024, sub, ha="left", va="center", fontsize=10.8, color=INK2)

# ── 제목 ─────────────────────────────────────────────────────────────
ax.text(.045, .962, "L01 파이프라인", fontsize=22, color=INK, fontweight="bold", va="center")
ax.text(.215, .960, "CASP17 ligand-series · BFT1 + 화합물 1,209개", fontsize=12.4,
        color=INK2, va="center")
ax.text(.965, .960, "RESIDUDES (634, 1단계)  /  RESIDUDES-X (077, 2단계)",
        fontsize=11.4, color=GRAY, ha="right", va="center")
ax.plot([.045, .965], [.933, .933], color="#e8e8e8", lw=1.2)

# ═══ 1단계 ═══════════════════════════════════════════════════════════
band(.886, BLUE, "1단계 — 리간드 1,209개를 결합 확률로 줄 세워 제출")
P1, W1 = lay(.045, .965, 6)
Y1, H1 = .700, .150
S1 = [("inference",        ["Boltz-2", "리간드당 30 pose", "6 seed × 5 sample"]),
      ("대표 구조 1개",     ["포켓 클러스터링", "→ 포즈 클러스터링", "→ medoid 1개"]),
      ("contact residue",  ["대표 포즈", "5 Å 이내 잔기"]),
      ("원 스코어",         ["boltz · gnina CNN 2종", "affinity · hac"]),
      ("rank 정규화",       ["라이브러리 1,209개 전체", "→ 결합확률 9정의"]),
      ("제출",             ["L01LG634.bind.txt", "1,209개 순위"])]
for (x, w), (h, l) in zip(P1, S1):
    box(x, w, Y1, H1, h, l, BLUE)
for i in range(5):
    arrow((P1[i][0] + W1, Y1 + H1 / 2), (P1[i + 1][0], Y1 + H1 / 2))

# ═══ oracle ══════════════════════════════════════════════════════════
band(.636, PURPLE, "oracle — 9정의 중 무엇을 제출할지 고르기 위한 별도 실험",
     "본 라인과 완전히 같은 파이프라인을 쓰고, 입력 분자만 다르다")
P2, W2 = lay(.045, .800, 4)
Y2, H2 = .452, .148
S2 = [("검증 분자 15개",      ["양성 3 — BFT-3 실험 검증 억제제", "음성 12 — 일반 상용 약물"]),
      ("동일 조건 생성",       ["분자당 30 pose", "15개 집합 안에서 9정의 계산"]),
      ("36쌍 AUC",            ["양성 3 × 음성 12 전수 비교", "AUC = 양성이 더 높을 확률"]),
      ("prob_combined 채택",  ["AUC 0.806 (공동 2위)", "Boltz-2 + gnina CNN 2종 합의"])]
for (x, w), (h, l) in zip(P2, S2):
    box(x, w, Y2, H2, h, l, PURPLE)
for i in range(3):
    arrow((P2[i][0] + W2, Y2 + H2 / 2), (P2[i + 1][0], Y2 + H2 / 2), color="#cdb8e8")
# oracle 결과 → 1단계 제출
arrow((P2[3][0] + W2, Y2 + H2 / 2), (P1[5][0] + W1 / 2, Y2 + H2 + .004),
      color=PURPLE, cs="angle,angleA=0,angleB=-90,rad=10", lw=1.9)
arrow((P1[5][0] + W1 / 2, Y2 + H2 + .004), (P1[5][0] + W1 / 2, Y1 - .003),
      color=PURPLE, lw=1.9)
ax.text(P1[5][0] + W1 / 2 + .012, (Y2 + H2 + Y1) / 2 + .004, "제출 정의\n결정",
        fontsize=10.2, color=PURPLE, va="center", ha="left", linespacing=1.5)

# ═══ 2단계 ═══════════════════════════════════════════════════════════
band(.372, ORANGE, "2단계 — binder 80개 · 실제로 맞혀야 할 결합 자리 132개",
     "copy가 1~4개로 달라져, 1단계의 도킹·배향 클러스터링은 의도적으로 우회했다")
P3, W3 = lay(.045, .965, 6)
Y3, H3 = .158, .150
S3 = [("inference",            ["AF3 · Boltz-2 · Protenix", "binder당 90 pose",
                                "3모델 × 6 seed × 5 sample"]),
      ("수집",                 ["ligand_iptm 재계산", "3모델 90 pose를", "한 표로 통합"]),
      ("포켓 발견",             ["copy별 리간드 centroid", "2.0 Å 클러스터링",
                                "→ dominant pocket"]),
      ("제출 구조 선정",        ["4키 사전식 정렬", "has_clash → coverage", "→ n_in_top → ligand_iptm"]),
      ("물리 유효성 교정",      ["04b PoseBusters → 04c gnina", "→ 04d MMFF",
                                "→ 04e altfind · 04f · 04g"]),
      ("독립 검증 → 제출",      ["exosite 중첩 · Zn 배위 · p2rank", "→ CASP LG 포맷",
                                "132/132 valid"])]
for (x, w), (h, l) in zip(P3, S3):
    box(x, w, Y3, H3, h, l, ORANGE)
for i in range(5):
    arrow((P3[i][0] + W3, Y3 + H3 / 2), (P3[i + 1][0], Y3 + H3 / 2))

ax.text(.045, .072, "모든 수치는 서버의 스크립트·산출물에서 확인한 값이다. "
        "단계별 상세·근거 경로는 06_파이프라인/파이프라인_정리.md 참조.",
        fontsize=10.4, color=GRAY, va="center")

fig.savefig(f"{OUT}/fig1_파이프라인_전체.png", dpi=200)
fig.savefig(f"{OUT}/fig1_파이프라인_전체.svg")
print("저장:", f"{OUT}/fig1_파이프라인_전체.png")
