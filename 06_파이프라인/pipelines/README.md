# L01 파이프라인 — 코드와 입출력

CASP17 타겟 **L01**(BFT1 + 화합물 1,209개)을 푸는 데 쓴 스크립트·입력·결과.
설계 의도와 근거는 [`../파이프라인_정리.md`](../파이프라인_정리.md)에 있고, **이 문서는 돌리는 방법**을 다룬다.

> **스크립트 50개 중 40개가 L01에서 실제로 실행됐다.** 나머지 10개는 범용 파이프라인의
> 일부로 이 타겟에서는 경로를 타지 않았다 — 어느 것이 어느 쪽인지는 아래 표에 전부 적었다.

---

## 폴더 구성

```
pipelines/
├── main_pipeline/            범용 co-folding 파이프라인 (L01은 일부만 사용)
│   ├── common/               공통 모듈 — 구조 I/O · 기하 · 스코어
│   └── pipelines/
│       ├── core/             수집 → 캐시 → 단백질 클러스터 → 포켓 → 리간드 클러스터
│       ├── boost/            물리 유효성 검사·교정
│       ├── analysis/         요약·시각화 (대회 후)
│       └── run_pipeline.py   config 1개로 전 스텝 순차 실행
├── stage1/                   1단계 전용 — 결합 확률 9정의 산출·제출
├── oracle/                   9정의 중 무엇을 제출할지 고르는 실험
├── stage2/                   2단계 전용 — Zn + multi-copy
│   ├── 01_inputs/            모델 3종 입력 생성 (json / yaml)
│   ├── 02_inference/         SLURM 러너
│   ├── 03_collect/           3모델 90 pose 통합
│   ├── 04_pipeline/          포켓 발견 · p2rank 교차검증
│   ├── 05_select/            ★ 제출 구조 선정 (4키)
│   ├── 06_submission/        CASP LG 포맷 생성
│   └── 07_validation/        물리 교정 + 독립 검증
├── inputs/                   없으면 못 도는 입력 (stage1 / oracle / stage2)
└── results/                  스크립트가 직접 뱉은 원본 산출물
```

---

## L01에서 실행된 것 / 안 된 것

**실행 여부는 "좋고 나쁨"이 아니다.** `main_pipeline`은 여러 타겟에 쓰는 범용 코드이고,
L01은 그중 일부 경로만 탔다. 특히 `core/3·4`는 **1단계는 쓰고 2단계는 쓰지 않는다** —
리간드 copy가 1~4개로 달라지면 단일 리간드를 전제한 도킹·배향 클러스터링이 무의미해지기 때문이다.

### main_pipeline/

| 스크립트 | 1단계 | 2단계 | 비고 |
|---|:---:|:---:|---|
| `common/{complex_io,geom,scoring}.py` | import | import | 구조 I/O · 기하 · 스코어 |
| `core/0b_cache_geometry.py` | ✓ | ✓ | 좌표 캐시 |
| `core/1_protein_cluster.py` | ✓ | ✓ | 단백질 형태 클러스터 |
| `core/2_pocket_candidates.py` | ✓ | ✓ | 포켓 후보 |
| `core/3_pocket_validate.py` | ✓ | — | **2단계는 multi-copy라 사용 안 함** |
| `core/4_ligand_cluster.py` | ✓ | — | 〃 |
| `core/0_rank_poses.py` | — | — | 1단계는 `stage1/1_rank_poses_boltz.py`, 2단계는 `--from cache` |
| `core/6_contact_residues.py` | — | — | `stage1/2_binding.py`가 자체 수행 (5 Å) |
| `boost/4c_posebusters.py` | — | ✓ | **PoseBusters 실행 (04b)** |
| `boost/4b_prep_validity.py` | — | — | 2단계는 `07_validation/prep_validity_stage2.py` |
| `boost/5b_refine.py` `5c_confidence.py` | — | — | 2단계는 `07_validation/` 자체 체인 |
| `analysis/8_visualize.py` `11_make_summary.py` | — | — | 범용 요약·시각화 |
| `analysis/12_score_table.py` + `run_score_table_l01.sh` | — | — | **대회 후** 채점표 |
| `run_pipeline.py` `run_pipeline.sh` | — | ✓ | 2단계가 `--only`로 0b·1·2만 호출 |

### stage1/ · oracle/ · stage2/

| 폴더 | 실행 | 미실행 |
|---|---|---|
| `stage1/` (8) | `1_rank_poses_boltz` `2_binding` `3_aggregate` `4_finalize` `6_consensus_pocket` `run_stage1_frag.sh` `run_stage1_all.sh` | `5_defs_viz` — 9정의 비교 대시보드 (판단 근거용) |
| `oracle/` (3) | 전부 | — |
| `stage2/` (18) | 전부 | — |

---

## ⚠ import 구조 — 실행하려면 배치를 맞춰야 한다

`stage1/`, `oracle/`, `main_pipeline/pipelines/` 아래 스크립트는 상단 **부트스트랩**으로
`common/` 패키지를 찾는다.

```python
_d = os.path.dirname(os.path.abspath(__file__))
while _d != os.path.dirname(_d) and not os.path.isdir(os.path.join(_d, "common")):
    _d = os.path.dirname(_d)          # common/ 을 가진 상위 폴더까지 거슬러 올라간다
sys.path.insert(0, _d)
import common.complex_io as cio
```

이 저장소는 **읽기 편하도록 나눈 배치**라 그대로 실행하면 `stage1/`과 `oracle/`이
`common/`을 찾지 못한다. 실행 전 원래 배치로 되돌린다.

```bash
mkdir -p pipeline
cp -r main_pipeline/common     pipeline/
cp -r main_pipeline/pipelines  pipeline/
cp -r stage1 oracle            pipeline/
# -> pipeline/{common, pipelines, stage1, oracle}
```

`stage2/`는 대부분 독립 실행형이다. 단 `04_pipeline/stage2_run_pockets.sh`는
`run_pipeline.py`를 호출하므로 위 배치가 필요하고,
`04_pipeline/validate_pockets_p2rank.py`는 `common/` 없이 단독으로 돈다.

---

## 입출력 계약

각 단계가 **무엇을 읽고 무엇을 쓰는지.**

### 1단계

| 단계 | 읽는 것 | 쓰는 것 |
|---|---|---|
| `1_rank_poses_boltz.py` | Boltz-2 출력 `seed_*/` | `00_collect/master_table.csv` |
| `core/0b` → `1` → `2` | `master_table.csv` | 좌표 캐시 · `01_protein_clusters/` · `02_pocket_candidates/` |
| `core/3` → `4` | 포켓 후보 | `03_pocket_validation/` · `04_ligand_clusters/` (대표 포즈) |
| `2_binding.py` | 대표 포즈 + SMILES | copy별 원 스코어 + `pocket_residues` (5 Å) |
| `3_aggregate.py` | fragment 전량 | **`binding_scores.csv`** — 9정의 × 1,209 |
| `4_finalize.py` | `binding_scores.csv` | **`L01LG<그룹>.bind.txt`** |
| `6_consensus_pocket.py` | `binding_scores.csv`의 `pocket_residues` | `consensus_pocket.txt` (포켓 예측 제출분) |

### oracle

| 단계 | 읽는 것 | 쓰는 것 |
|---|---|---|
| `make_oracle_yaml.py` | `oracle_ligands.tsv` + 템플릿 | `affinity_yaml/*.yaml` (15) |
| `run_oracle_boltz.sh` | yaml | Boltz-2 구조 |
| `stage1/run_stage1_frag.sh` | 그 구조 | 15개 집합 안에서의 9정의 |
| `s1_oracle_auc.py` | 9정의 + 라벨 | **9정의 AUC 순위 (표준출력)** |

### 2단계

| 단계 | 읽는 것 | 쓰는 것 |
|---|---|---|
| `01_inputs/*` | `L01.smiles.stage2.csv` | AF3 json · Boltz yaml · Protenix json |
| `02_inference/*` | 위 입력 | binder당 90 구조 (`seed_<S>/sample_<M>/model.cif`) |
| `03_collect/collect_consensus.py` | 3모델 출력 | `master_table.csv` (`ligand_iptm` 재계산) |
| `04_pipeline/stage2_run_pockets.sh` | `master_table.csv` + `L01_template.conf` | 포켓 클러스터 (`run_pipeline.py` 0b·1·2) |
| `05_select/stage2_select_multicopy.py` | 포켓 결과 | **`stage2_mc_selection.csv`** + 후보 표 |
| `07_validation/prep_validity_stage2.py` → `boost/4c_posebusters.py` | 선정 구조 | `04b_posebusters/posebusters.csv` |
| `07_validation/refine_stage2.py` → `refine_mmff_stage2.py` → `find_clean_alt.py` | 위 결과 | `04c_refined/` → `04d_mmff/` → `04e_altfind/` |
| `07_validation/exosite_overlap.py` · `pose_zn_distance.py` · `pose_validation.py` | 최종 선정 + `exo_ref/*.cif` | 검증 CSV 3종 |
| `06_submission/make_lg_percomplex.py` | 최종 선정 | **CASP LG 제출 파일** |

---

## 실행 순서

```bash
source env_setup.sh          # 경로·도구 설정 (저장소 루트의 .example 참고)
```

### 1단계 — 리간드 1,209개

```bash
# (a) oracle — 결합확률 정의 선택 (1회)
python oracle/make_oracle_yaml.py --template-yaml <기존 YAML> \
       --ligands inputs/oracle/oracle_ligands.tsv --out-dir $ORA/affinity_yaml
for i in 0 1 2; do sbatch oracle/run_oracle_boltz.sh $i 3; done
for y in $ORA/affinity_yaml/*.yaml; do
  bash stage1/run_stage1_frag.sh $(basename $y .yaml) $ORA/runs $ORA/smi $ORA/outputs
done
python oracle/s1_oracle_auc.py --outputs $ORA/outputs --ligands inputs/oracle/oracle_ligands.tsv
#  -> 9정의 AUC 순위. L01에서는 prob_combined 채택 (AUC 0.806).

# (b) 본 라인 — fragment 1,209개
for i in 0 1 2; do sbatch stage1/run_stage1_all.sh $i 3; done      # GPU 3장 분할
python stage1/3_aggregate.py --outputs $OUT --out-dir $OUT/stage1  # 전량 완료 후 1회
python stage1/4_finalize.py  --stage1-dir $OUT/stage1 \
       --definition prob_combined --target L01 --group <그룹> --out-dir $OUT/final/stage1
python stage1/6_consensus_pocket.py --scores $OUT/stage1/binding_scores.csv --min-frac 0.5
```

> `3_aggregate.py`는 **전 fragment가 끝난 뒤에만** 의미가 있다.
> 9정의 중 8개가 라이브러리 1,209개 전체의 순위 정규화를 쓰기 때문이다.

### 2단계 — binder 80개 (Zn + multi-copy)

```bash
# (a) 입력 생성 — 모델 3종
python stage2/01_inputs/stage2_af3_inputs.py --csv inputs/stage2/L01.smiles.stage2.csv ...
python stage2/01_inputs/stage2_pt2_inputs.py --csv inputs/stage2/L01.smiles.stage2.csv ...
python stage2/01_inputs/stage2_bt2_inputs.py --csv inputs/stage2/L01.smiles.stage2.csv ...

# (b) inference — binder당 90 pose (3모델 x 6 seed x 5 sample)
sbatch --array=0-5%3 stage2/02_inference/run_af3_binders_stage2.sh
sbatch --array=0-5%3 stage2/02_inference/run_protenix_binders_stage2.sh
sbatch --array=0-5%3 stage2/02_inference/run_bt2_binders_stage2.sh

# (c) 수집 + 포켓 발견   ※ L01_template.conf 의 __LIG__ 를 binder ID로 치환해 돈다
MODELS=pt2,bt2,af3 bash stage2/04_pipeline/stage2_run_pockets.sh

# (d) 제출 구조 선정 — has_clash -> coverage -> n_in_top -> ligand_iptm
python stage2/05_select/stage2_select_multicopy.py --cons <binders 루트>

# (e) 물리 유효성 교정  04b -> 04c -> 04d -> 04e -> 04f
python stage2/07_validation/prep_validity_stage2.py --sel ... --smiles ... --out 04b_posebusters
$PB    main_pipeline/pipelines/boost/4c_posebusters.py --manifest ... --out posebusters.csv
python stage2/07_validation/refine_stage2.py      --sel ... --posebusters ... --out 04c_refined
python stage2/07_validation/refine_mmff_stage2.py --sel ... --posebusters ... --out 04d_mmff
python stage2/07_validation/find_clean_alt.py     --candidates ... --binders ... --out 04e_altfind

# (f) 독립 검증
python stage2/04_pipeline/validate_pockets_p2rank.py --candidates ... --reference ... --out ...
python stage2/07_validation/exosite_overlap.py  <selection.csv> inputs/stage2/exo_ref
python stage2/07_validation/pose_zn_distance.py --sel <selection.csv>
python stage2/07_validation/pose_validation.py  <selection.csv> <참조 구조>

# (g) 제출 파일
CASP_GROUP=<그룹> CASP_AUTHOR=<이름> python stage2/06_submission/make_lg_percomplex.py
```

---

## `inputs/` — 없으면 멈추는 것

| 파일 | 무엇 | 없으면 |
|---|---|---|
| `inputs/stage1/target.fasta` | BFT1 364 aa | 생성 불가 |
| `inputs/stage1/L01_ligands.tsv` | 리간드 1,209개 SMILES | 생성 대상이 없음 |
| `inputs/oracle/oracle_ligands.tsv` | **양성 3 / 음성 12 + 라벨** | **oracle 재현 불가** |
| `inputs/oracle/smi/*.smi` (15) | 분자별 SMILES | yaml 생성 불가 |
| `inputs/oracle/affinity_yaml/*.yaml` (15) | Boltz-2 입력 | — (생성물, 재현 대조용) |
| `inputs/stage2/L01.smiles.stage2.csv` | **공식 80 binder + copy 수** | 2단계 전체 불가 |
| `inputs/stage2/L01_template.conf` | `run_pipeline.py` config 틀 | **포켓 단계 불가** |
| `inputs/stage2/exo_ref/7pol.cif` `7pou.cif` | BFT-3 + 억제제 복합체 | exosite 검증 불가 |

> `L01_ligands.tsv`는 binder별 `ligand.tsv` 1,209개를 **하나로 재구성**한 파일이다.
> 대회 당시에는 개별 파일로 존재했다.

**포함하지 않은 것** — MSA(`unpaired_A.a3m`, 1.5 MB)는 팀 공용 산출물이라 넣지 않았다.
co-folding 입력에 필요하므로 **직접 생성하거나 모델의 MSA 파이프라인을 쓰면 된다.**
`affinity_yaml/*.yaml`의 `msa:` 경로를 자기 파일로 바꿀 것.

## `results/` — 스크립트가 직접 뱉은 것

| 파일 | 만든 스크립트 | 내용 |
|---|---|---|
| `results/stage1/binding_scores.csv` | `3_aggregate.py` | **9정의 × 1,209** |
| `results/stage1/L01LG634.bind.txt` | `4_finalize.py` | **1단계 제출본** |
| `results/stage2/stage2_mc_selection_final.csv` | `05_select` + 교정 체인 | **최종 제출 구조 80개와 선정 근거** |
| `results/stage2/posebusters_final.csv` | `4c_posebusters.py` | 최종 물리 검사 (132 copy) |
| `results/stage2/posebusters_mmff.csv` | 〃 | MMFF 교정 후 |
| `results/stage2/pose_validation.csv` | `pose_validation.py` | 포즈 검증 |
| `results/stage2/exosite_overlap.csv` | `exosite_overlap.py` | exosite 중첩 거리 |

> 여기는 **원본 출력**이다. 이것을 가공·분석한 표는 `../../01_문제정의_성적/` ~
> `../../05_다른그룹과의비교/`의 `tables/`에 있다.

---

## 실행 환경과 비용

| 표기 | 내용 |
|---|---|
| **stdlib** | 순수 Python 3 — 수집·취합·선정 |
| **sci** | `gemmi` + `rdkit` + `numpy` (+ `matplotlib`) — 구조를 다루는 스크립트 |
| **pb** | `posebusters` — 물리 유효성 검사 전용 (별도 env) |
| 외부 바이너리 | **gnina**(singularity) · **p2rank**(java) · **AlphaFold3 / Protenix2 / Boltz-2** |

- 2단계 inference: SLURM `--array=0-5%3`, 작업당 **RTX4090 1장 · 최대 24시간**
- 1단계는 fragment를 **GPU 3장으로 분할**해 돌렸다 (`run_stage1_all.sh $i 3`)
- 재시작 안전: 최종 산출물이 있으면 skip — 중단 후 재실행하면 이어서 진행

### 스모크 테스트

전체를 돌리기 전에 환경만 확인한다.

```bash
python -c "import gemmi, rdkit, numpy; print('sci OK')"
python oracle/s1_oracle_auc.py --help          # stdlib 경로
head -3 inputs/oracle/oracle_ligands.tsv       # 입력이 제자리에 있나
```

---

## 경로 규약

스크립트·config·입력의 경로는 모두 **자리표시자**다.

```
/path/to/casp17-ligand/...        → 자신의 작업 루트
USERNAME                          → 자신의 계정
<그룹> / CASP_GROUP               → 자신의 CASP 등록 코드
```

저장소 루트의 `env_setup.sh.example`을 복사해 채운 뒤 `source` 한다.

### ⚠ 주석이 아니라 코드에 박혀 있는 자리표시자 3곳

gnina는 singularity 컨테이너로 실행되고, 컨테이너 안에서 입출력 파일이 보이려면
`--bind`에 **작업 루트의 마운트 최상위 경로**를 줘야 한다. 이 값은 환경마다 달라서
자리표시자 `/path/to`로 바꿔 뒀다 — **고치지 않고 돌리면 이 세 곳이 실패한다.**

| 파일 | 줄 |
|---|---|
| `stage2/07_validation/refine_stage2.py` | 41 |
| `main_pipeline/pipelines/boost/5b_refine.py` | 73 |
| `main_pipeline/common/scoring.py` | 57 |

세 곳 모두 바로 위에 같은 내용의 `# ※` 주석이 붙어 있다. 찾는 법:

```bash
grep -rn '"--bind", "/path/to"' .
```

영향 범위는 **gnina를 쓰는 단계 전체** — 1단계의 CNN 스코어 2종, 2단계의 04c 교정이다.
gnina를 쓰지 않는 단계(수집·포켓 발견·선정·PoseBusters·MMFF)는 영향이 없다.

---

## 한계 — 재현되지 않는 것

- **co-folding 모델과 대용량 구조는 포함하지 않는다.** AF3 / Boltz-2 / Protenix2는
  별도 설치가 필요하고, 생성 구조(수만 개 `.cif`)는 저장소에 넣지 않았다.
- **1단계 공식 성적표가 공개되지 않았다.** 결합 확률·포켓 예측의 정확도는 아직 측정 불가다.
  수치를 인용할 때는 제출본 `results/stage1/L01LG634.bind.txt`를 1차 출처로 삼을 것.
- **`s1_oracle_auc.py`는 표준출력으로만 결과를 낸다.** AUC 표를 파일로 남기지 않았다.
