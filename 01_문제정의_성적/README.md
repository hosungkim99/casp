# 01. 문제 정의와 성적

CASP17 Pharma(L01 + L02) 결과 분석 — A 항목.

## 폴더 구성

| 파일 | 내용 |
|---|---|
| `정리한내용.md` | **분석 본문** (문제 정의, 공식 성적표, 순위 민감도) |
| `지표정의.md` | 채점 지표의 정의와 수식 — 출처·원문 인용 포함 |
| `성공실패_분류.md` | **80개 타겟의 성공·실패 분류** + 생성/선택 실패 원인 추적 |
| `시각자료_설명.md` | 그림별 설명 — 무엇을/왜/어떻게 읽는지 + 추가 그림 후보 |
| `figures/` | 그림 (PNG) |
| `tables/` | 표 (CSV, Markdown) |
| `scripts/` | 표·그림 생성 스크립트 |

## 이 폴더에 담는 것

1. **공식 결과 정리** — 리더보드 3지표 × (L01 / L02 / Pharma) = 9개 그래프·표 + 지표 정의
2. **성적이 좋거나 나쁜 타겟 정리** — 목록과 기준까지만. 구체 분석·시각화는 03·04에서
3. **우리 팀의 문제 해결 과정** — 한 장 요약 도식만. 상세는 06에서

## 결론 두 줄

우리 팀 RESIDUDES-X(077)는 **Pharma 42팀 중 2위**(평균 pose grade 1.015)이며,
이 순위는 **L01(3위)이 끌어올리고 L02(17위)가 끌어내린** 결과다.

L01 80개 타겟 중 온전히 맞힌 것은 **13개(16%)**. 성패를 가른 축은 **리간드 copy 수**이고
(1 copy 32% → 2 copy 3% → 3 copy 이상 0%), 우리 실패의 대부분은 생성이 아니라 **선택**에서 났다.

## 산출물

### 그림

`figures/leaderboard_{집계}_{지표}.png` — 3 집계 × 3 지표 = **9장**

| 집계 \ 지표 | `grade` (평균 pose grade) | `pli` (평균 lDDT-PLI) | `z` (Z-score 합, −2 floor) |
|---|---|---|---|
| `pharma` (109 타겟) | **2위** (1.0145) | **2위** (0.3890) | **4위** (42.600) |
| `L01` (80 타겟) | **3위** (1.0573) | **4위** (0.4024) | **4위** (43.496) |
| `L02` (29 타겟) | **17위** (0.8966) | **25위** (0.3519) | **26위** (−0.896) |

→ 표의 숫자는 우리 팀(077)의 순위와 값. 공식 리더보드의 주 지표는 `grade`다.

### 표

| 파일 | 내용 |
|---|---|
| `tables/leaderboard_{pharma,L01,L02}.csv` | 42팀 전체 (grade / lDDT-PLI / Z-score + 각 순위) |
| `tables/leaderboard_{pharma,L01,L02}_{grade,pli,z}.md` | 지표별 정렬 Markdown 표 9종 — 발표자료에 붙여쓰기용 |
| `tables/leaderboard_all.csv` | 3개 집계를 `subset` 컬럼으로 합친 마스터 파일 |
| `tables/L01_target_ranking.{csv,md}` | L01 80개 타겟을 42팀 평균 grade로 랭킹 |
| `tables/L01_case_classification.{csv,md}` | 80개 타겟 성공·실패 6분류 (copy 단위) |
| `tables/proxy_validation.csv` | 대리 정답 방식의 검증 결과 |
| `tables/L01_candidate_scan.csv` | 79타겟 × 90 생성 포즈 스캔 — 생성/선택 실패 판정 |

### 스크립트

| 파일 | 역할 |
|---|---|
| `scripts/make_leaderboard.py` | 리더보드 9개 그래프·표 |
| `scripts/target_ranking.py` | 타겟 난이도 랭킹 |
| `scripts/case_classification.py` | 성공·실패 6분류 |
| `scripts/proxy_lib.py` | 대리 정답 비교 라이브러리 (Kabsch + 그래프 대칭 RMSD) |
| `scripts/validate_proxy.py` | 대리 정답 방식 검증 |
| `scripts/scan_candidates.py` | 생성 포즈 90개 스캔 |

## 재현 방법

```bash
python scripts/make_leaderboard.py      # 리더보드 9종
python scripts/target_ranking.py        # 타겟 랭킹
python scripts/case_classification.py   # 성공·실패 분류 (먼저 실행해야 함)
python scripts/validate_proxy.py        # 대리 정답 검증
python scripts/scan_candidates.py S1 S2 F1 F2 F3 F4   # 생성 포즈 스캔 (~5분)
```

입력: `../../presentation/data_official/` (CASP 공식), `../../targets/L01/` (우리 생성물)

## 검증 상태

공식 리더보드와 **42개 그룹 전부 일치**한다 (grade·lDDT-PLI는 반올림 오차 ±0.0005 이내,
Z-score는 소수 3자리까지 정확히 일치). 재계산 식은 `정리한내용.md`의 A-2 절에 적었다.

## 미해결

1. **`pocket contact recall` / `interaction recall`의 정의**를 찾지 못했다. CASP17 신규 지표로 보인다.
   나머지 지표 정의는 모두 확보했다 → `지표정의.md`
2. **1단계 공식 성적표**(결합 확률 ranking, 포켓 예측)가 공개되지 않은 것으로 보인다.
   → 1단계 성적은 `stage1_result.txt`(정답)와 우리 제출본으로 **직접 계산**해야 한다.
