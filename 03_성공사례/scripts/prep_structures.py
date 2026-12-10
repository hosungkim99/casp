#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
CASP LG 제출 파일을 PyMOL이 읽을 수 있는 형태로 쪼개고, 공통 좌표계로 중첩한다.

  <타겟>LG077_1  →  prot.pdb / lig1.mol, lig2.mol, ... / zn.mol

기준 프레임은 L011043 의 우리 제출 단백질이다(성공 사례 중 1 copy, 대리정답 신뢰).
모든 구조를 이 프레임의 Cα 로 Kabsch 중첩해 저장하므로, 여러 타겟의 리간드를
한 화면에 겹쳐도 좌표가 맞는다.

출력: <WORK>/aligned/<타겟>_{ours,ref}/...
"""
import sys, os, re, shutil
import numpy as np

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{ROOT}/CASP_presentation/01_문제정의_성적/scripts")
from proxy_lib import kabsch

SUB  = f"{ROOT}/targets/L01/binders/stage2_submit_final/L01"
RES  = f"{ROOT}/targets/L01/L01_results"
WORK = sys.argv[1] if len(sys.argv) > 1 else "/tmp/l01_aligned"
REF_FRAME = "L011043"


def parse_lg(path):
    """CASP LG(또는 _l/_t) 파일 → (pdb_lines, [(code, molblock_lines)])."""
    lines = open(path).read().splitlines()
    pdb = [l for l in lines if l.startswith(("ATOM", "TER", "HETATM"))]
    starts = [i for i, l in enumerate(lines) if l.startswith("LIGAND ")]
    ligs = []
    for k, s in enumerate(starts):
        end = starts[k+1] if k+1 < len(starts) else len(lines)
        code = lines[s].split()[2] if len(lines[s].split()) > 2 else "LIG"
        blk = lines[s+1:end]
        ci = next((i for i, l in enumerate(blk)
                   if re.match(r"^\s*\d+\s+\d+\s+.*V2000\s*$", l)), None)
        if ci is None:
            continue
        # molblock 은 counts 줄의 3줄 앞(헤더 3줄)부터
        st = max(0, ci - 3)
        e = next((i for i, l in enumerate(blk[st:], st) if l.strip() == "M  END"), len(blk)-1)
        ligs.append((code, blk[st:e+1]))
    return pdb, ligs


def pdb_ca(pdb):
    return {int(l[22:26]): np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            for l in pdb if l.startswith("ATOM") and l[12:16].strip() == "CA"}


def move_pdb(pdb, U, t):
    out = []
    for l in pdb:
        if not l.startswith(("ATOM", "HETATM")):
            out.append(l); continue
        x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        y = U @ x + t
        out.append(f"{l[:30]}{y[0]:8.3f}{y[1]:8.3f}{y[2]:8.3f}{l[54:]}")
    return out


def move_mol(blk, U, t):
    ci = next(i for i, l in enumerate(blk) if re.match(r"^\s*\d+\s+\d+\s+.*V2000\s*$", l))
    n = int(blk[ci][:3])
    out = blk[:ci+1]
    for l in blk[ci+1:ci+1+n]:
        x = np.array([float(l[0:10]), float(l[10:20]), float(l[20:30])])
        y = U @ x + t
        out.append(f"{y[0]:10.4f}{y[1]:10.4f}{y[2]:10.4f}{l[30:]}")
    out += blk[ci+1+n:]
    return out


def dump(tag, pdb, ligs, U, t, outdir):
    os.makedirs(outdir, exist_ok=True)
    open(f"{outdir}/prot.pdb", "w").write("\n".join(move_pdb(pdb, U, t)) + "\nEND\n")
    k = 0
    for code, blk in ligs:
        b = move_mol(blk, U, t)
        if code.upper() == "ZN":
            open(f"{outdir}/zn.mol", "w").write("\n".join(b) + "\n")
        else:
            k += 1
            open(f"{outdir}/lig{k}.mol", "w").write("\n".join(b) + "\n")
    return k


if __name__ == "__main__":
    import pandas as pd
    s = pd.read_csv(f"{ROOT}/CASP_presentation/03_성공사례/tables/S_choice_summary.csv").set_index("target")
    if os.path.isdir(WORK):
        shutil.rmtree(WORK)
    ref_pdb, _ = parse_lg(f"{SUB}/{REF_FRAME}LG077_1")
    ref_ca = pdb_ca(ref_pdb)
    I, Z = np.eye(3), np.zeros(3)

    for t in s.index:
        o = f"{SUB}/{t}LG077_1"
        if not os.path.exists(o):
            continue
        pdb, ligs = parse_lg(o)
        ca = pdb_ca(pdb)
        com = sorted(set(ca) & set(ref_ca))
        U, tr = kabsch(np.array([ca[i] for i in com]), np.array([ref_ca[i] for i in com]))
        n = dump("ours", pdb, ligs, U, tr, f"{WORK}/{t}_ours")

        pg = int(s.loc[t, "proxy_group"])
        pl, pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l", f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
        if os.path.exists(pl) and os.path.exists(pt):
            rpdb, _ = parse_lg(pt)
            _, rligs = parse_lg(pl)
            rca = pdb_ca(rpdb)
            com = sorted(set(rca) & set(ref_ca))
            U2, tr2 = kabsch(np.array([rca[i] for i in com]),
                             np.array([ref_ca[i] for i in com]))
            dump("ref", rpdb, rligs, U2, tr2, f"{WORK}/{t}_ref")
        print(f"  {t}: 리간드 {n}개 저장")
    print(f"\n저장: {WORK}")
