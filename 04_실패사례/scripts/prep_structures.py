#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
80개 타겟 전부의 우리 제출본과 대리 정답을 공통 좌표계로 쪼개 저장한다.

03 폴더의 prep_structures.py 를 그대로 쓰되 대상이 성공 29개가 아니라 **80개 전체**다.
fig1 (우리 포즈 80개 중첩) 과 fig3 (사례 5개 패널) 이 이 출력을 쓴다.

사용:  python scripts/prep_structures.py [출력디렉토리]
출력:  <WORK>/<타겟>_{ours,ref}/{prot.pdb, lig1.mol, ..., zn.mol}
"""
import sys, os, shutil
import numpy as np, pandas as pd

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{ROOT}/CASP_presentation/01_문제정의_성적/scripts")
sys.path.insert(0, f"{ROOT}/CASP_presentation/03_성공사례/scripts")
from proxy_lib import kabsch
from prep_structures import parse_lg, pdb_ca, dump, REF_FRAME

SUB  = f"{ROOT}/targets/L01/binders/stage2_submit_final/L01"
RES  = f"{ROOT}/targets/L01/L01_results"
T03  = f"{ROOT}/CASP_presentation/03_성공사례/tables"
T04  = f"{ROOT}/CASP_presentation/04_실패사례/tables"
WORK = sys.argv[1] if len(sys.argv) > 1 else "/tmp/l01_aligned_all"

proxy = {}
for f, col in ((f"{T03}/S_choice_summary.csv", "proxy_group"),
               (f"{T04}/F_choice_summary.csv", "proxy_group")):
    d = pd.read_csv(f).set_index("target")
    proxy.update({t: int(d.loc[t, col]) for t in d.index})

if os.path.isdir(WORK):
    shutil.rmtree(WORK)
ref_pdb, _ = parse_lg(f"{SUB}/{REF_FRAME}LG077_1")
ref_ca = pdb_ca(ref_pdb)

n_ok = 0
for t in sorted(proxy):
    o = f"{SUB}/{t}LG077_1"
    if not os.path.exists(o):
        continue
    pdb, ligs = parse_lg(o)
    ca = pdb_ca(pdb)
    com = sorted(set(ca) & set(ref_ca))
    U, tr = kabsch(np.array([ca[i] for i in com]), np.array([ref_ca[i] for i in com]))
    n = dump("ours", pdb, ligs, U, tr, f"{WORK}/{t}_ours")

    pg = proxy[t]
    pl, pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l", f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
    if os.path.exists(pl) and os.path.exists(pt):
        rpdb, _ = parse_lg(pt)
        _, rligs = parse_lg(pl)
        rca = pdb_ca(rpdb)
        com = sorted(set(rca) & set(ref_ca))
        U2, tr2 = kabsch(np.array([rca[i] for i in com]), np.array([ref_ca[i] for i in com]))
        dump("ref", rpdb, rligs, U2, tr2, f"{WORK}/{t}_ref")
    n_ok += 1
print(f"저장: {WORK}  (타겟 {n_ok}개)")
