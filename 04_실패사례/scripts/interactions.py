#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
실패 포즈의 상호작용 분석 — **우리가 틀렸을 때 리간드는 어디에 가 있었나.**

03 폴더의 interactions.py 를 실패 타겟에 적용하면서 두 가지를 더한다.

  (1) **copy 단위 분리.** 03 에서는 다중 copy 의 접촉이 합산돼 copy 별 해석이 불가능했다.
      여기서는 우리 제출본의 copy 하나하나를 따로 분류한다.
  (2) **자리 이름 붙이기.** 03 에서 성공 29개가 전부 같은 exosite 였으므로,
      그 자리를 기준으로 실패 포즈가 ① 같은 주머니 안인가 ② 아연 활성부위인가
      ③ 전혀 다른 자리인가 를 가린다.

자리 정의 (03 §3 의 접촉 빈도에서 뽑음)
  exosite      : ILE190 LEU192 TYR232 ASN257 LYS259 ALA260 TYR263 TYR268  (성공 29개의 공통 주머니)
  aromatic_box : PHE105 TYR106 PRO109 PHE110 LEU151 LEU153 TRP273 MET308  (L011160 의 두 번째 포켓)
  zinc         : 촉매 Zn 에서 6.0 A 이내

⚠ 접촉 비교의 기준은 실험 구조가 아니라 **대리 정답(1등 팀의 예측 구조)** 이다.
   자리 분류(exosite / zinc / other) 자체는 우리 구조만 쓰므로 대리 정답과 무관하다.

출력
  tables/F_interactions.csv   (타겟별 — 대리 정답과의 접촉 비교)
  tables/F_copy_sites.csv     (우리 제출본 copy 하나당 한 행 — 자리 분류)
  tables/F_contact_detail.csv (극성 접촉 상세)
"""
import sys, os, re
import numpy as np, pandas as pd

ROOT = os.environ.get("CASP_USER_ROOT", "/path/to/casp17-ligand/users/USERNAME")  # 자리표시자: export CASP_USER_ROOT=... 로 지정
sys.path.insert(0, f"{ROOT}/CASP_presentation/01_문제정의_성적/scripts")
from proxy_lib import read_casp_ligands, binding_site, kabsch

SUB  = f"{ROOT}/targets/L01/binders/stage2_submit_final/L01"
RES  = f"{ROOT}/targets/L01/L01_results"
OUT  = f"{ROOT}/CASP_presentation/04_실패사례/tables"
T02  = f"{ROOT}/CASP_presentation/02_정답후보및_우리선택/tables"
OFF  = f"{ROOT}/presentation/data_official/ligand_all_pose_scores.csv"

POLAR = {"N", "O", "F"}
CUT_CONTACT, CUT_POLAR, CUT_ZN, CUT_ZN_SITE = 4.0, 3.5, 2.8, 6.0
EXOSITE = {190, 192, 232, 257, 259, 260, 263, 268}
AROBOX  = {105, 106, 109, 110, 151, 153, 273, 308}
MIN_OVERLAP = 4          # 자리로 인정할 최소 공통 residue 수


def read_protein(path):
    ca, heavy, name = {}, [], {}
    for l in open(path):
        if not l.startswith("ATOM"):
            continue
        el = (l[76:78].strip() or l[12:16].strip()[0])
        if el == "H":
            continue
        rn = int(l[22:26])
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        heavy.append((rn, el, xyz))
        name[rn] = l[17:20].strip()
        if l[12:16].strip() == "CA":
            ca[rn] = xyz
    return ca, heavy, name


def read_cofactors(path):
    lines = open(path).read().splitlines()
    starts = [i for i, l in enumerate(lines) if l.startswith("LIGAND ")]
    out = []
    for k, s in enumerate(starts):
        code = lines[s].split()[2] if len(lines[s].split()) > 2 else "?"
        if code.upper() != "ZN":
            continue
        end = starts[k+1] if k+1 < len(starts) else len(lines)
        blk = lines[s:end]
        ci = next((i for i, l in enumerate(blk)
                   if re.match(r"^\s*\d+\s+\d+\s+.*V2000\s*$", l)), None)
        if ci is None:
            continue
        n = int(blk[ci][:3])
        for l in blk[ci+1:ci+1+n]:
            out.append(np.array([float(l[0:10]), float(l[10:20]), float(l[20:30])]))
    return out


def contacts_of(coords, els, heavy, name):
    """리간드 copy 하나의 접촉 residue 집합과 극성 접촉 목록."""
    res, polar = set(), []
    for rn, el, xyz in heavy:
        d = np.linalg.norm(coords - xyz, axis=1)
        if d.min() <= CUT_CONTACT:
            res.add(rn)
        if el in POLAR:
            for i in np.where(d <= CUT_POLAR)[0]:
                if els[i] in POLAR:
                    polar.append((rn, name.get(rn, "?"), el, els[i], round(float(d[i]), 2)))
    return res, polar


def label(res, zn_min):
    """자리 이름. 아연 쪽이 우선 — 활성부위 오답을 놓치지 않기 위해."""
    ex, ab = len(res & EXOSITE), len(res & AROBOX)
    if zn_min is not None and zn_min <= CUT_ZN_SITE:
        return "아연 활성부위", ex, ab
    if ex >= MIN_OVERLAP and ex >= ab:
        return "exosite", ex, ab
    if ab >= MIN_OVERLAP:
        return "방향족 상자", ex, ab
    return "그 밖의 자리", ex, ab


def _run():
  off = pd.read_csv(OFF, dtype={"group_id": str})
  off = off[(off.assessment.str.startswith("L01")) & (off.group_id == "077")]
  fs = pd.read_csv(f"{OUT}/F_choice_summary.csv").set_index("target")
  bk = pd.read_csv(f"{T02}/L01_buckets.csv").set_index("target")
  
  rows, copies, detail = [], [], []
  for t in fs.index:
      pg = int(fs.loc[t, "proxy_group"])
      ours = f"{SUB}/{t}LG077_1"
      pl, pt = f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_l", f"{RES}/L01LG{pg:03d}/{t}LG{pg:03d}_1_t"
      if not all(os.path.exists(x) for x in (ours, pl, pt)):
          print(f"  {t}: 파일 없음"); continue
  
      o_ligs = read_casp_ligands(ours)
      o_ca, o_heavy, o_name = read_protein(ours)
      o_zn = read_cofactors(ours)
      r_ligs = read_casp_ligands(pl)
      r_ca, r_heavy, r_name = read_protein(pt)
  
      site = binding_site([(rn, x) for rn, el, x in r_heavy], [c for _, _, c in r_ligs])
      common = sorted(site & set(o_ca) & set(r_ca))
      if len(common) < 3:
          print(f"  {t}: 정렬 residue 부족"); continue
      U, tr = kabsch(np.array([o_ca[i] for i in common]), np.array([r_ca[i] for i in common]))
      mv = lambda X: (U @ np.atleast_2d(X).T).T + tr
  
      o_ligs_m  = [(c, e, mv(x)) for c, e, x in o_ligs]
      o_heavy_m = [(rn, el, mv(x)[0]) for rn, el, x in o_heavy]
      o_zn_m    = [mv(z)[0] for z in o_zn]
  
      # ── copy 단위: 우리 제출본
      o_res_all, o_pol_all = set(), []
      for ci, (code, els, xyz) in enumerate(o_ligs_m, 1):
          res, pol = contacts_of(xyz, els, o_heavy_m, o_name)
          o_res_all |= res; o_pol_all += pol
          zmin = (round(float(min(np.linalg.norm(xyz - z, axis=1).min() for z in o_zn_m)), 2)
                  if o_zn_m else None)
          lab, ex, ab = label(res, zmin)
          # 이 copy 가 대리 정답의 어느 copy 와 가장 많이 겹치는가
          best_j, best_sh = None, -1
          for j, (_, _, rx) in enumerate(r_ligs, 1):
              rres, _ = contacts_of(rx, [e for e in r_ligs[j-1][1]],
                                    [(rn, el, x) for rn, el, x in r_heavy], r_name)
              sh = len(res & rres)
              if sh > best_sh:
                  best_sh, best_j, best_res = sh, j, rres
          copies.append(dict(target=t, who="우리", copy=ci, n_contacts=len(res),
              site=lab, exosite_overlap=ex, arobox_overlap=ab, zn_min_dist=zmin,
              n_polar=len(pol), best_match_ref_copy=best_j, shared_with_ref=best_sh,
              res=";".join(f"{o_name.get(r,'?')}{r}" for r in sorted(res))))
  
      # ── copy 단위: 대리 정답
      r_res_all, r_pol_all = set(), []
      for ci, (code, els, xyz) in enumerate(r_ligs, 1):
          res, pol = contacts_of(xyz, els, [(rn, el, x) for rn, el, x in r_heavy], r_name)
          r_res_all |= res; r_pol_all += pol
          copies.append(dict(target=t, who="대리정답", copy=ci, n_contacts=len(res),
              site=label(res, None)[0], exosite_overlap=len(res & EXOSITE),
              arobox_overlap=len(res & AROBOX), zn_min_dist=None, n_polar=len(pol),
              best_match_ref_copy=None, shared_with_ref=None,
              res=";".join(f"{r_name.get(r,'?')}{r}" for r in sorted(res))))
  
      shared = o_res_all & r_res_all
      zn_min = (round(float(min(np.linalg.norm(np.vstack([c for _, _, c in o_ligs_m]) - z, axis=1).min()
                                for z in o_zn_m)), 2) if o_zn_m else None)
      oo = off[off.assessment == t]
      rows.append(dict(target=t, ftype=str(fs.loc[t, "ftype"]), n_copies=int(fs.loc[t, "n_copies"]),
          proxy_group=pg, proxy_reliable=bool(fs.loc[t, "proxy_reliable"]),
          our_contacts=len(o_res_all), ref_contacts=len(r_res_all), shared=len(shared),
          recall=round(len(shared)/len(r_res_all), 3) if r_res_all else None,
          precision=round(len(shared)/len(o_res_all), 3) if o_res_all else None,
          jaccard=round(len(shared)/len(o_res_all | r_res_all), 3) if (o_res_all | r_res_all) else None,
          our_polar=len(o_pol_all), ref_polar=len(r_pol_all),
          zn_min_dist=zn_min, zn_coordinated=(zn_min is not None and zn_min <= CUT_ZN),
          our_sites=";".join(sorted({c["site"] for c in copies if c["target"] == t and c["who"] == "우리"})),
          ref_sites=";".join(sorted({c["site"] for c in copies if c["target"] == t and c["who"] == "대리정답"})),
          official_pocket_recall=round(float(oo.pocket_recall.max()), 3) if len(oo) else None,
          official_interaction_recall=round(float(oo.interaction_recall.max()), 3) if len(oo) else None,
          official_lddt_pli=round(float(oo.lddt_pli.max()), 3) if len(oo) else None,
          submitted_rmsd_official=fs.loc[t, "submitted_rmsd_official"],
          teams_any=int(bk.loc[t, "teams_any"]),
          our_res=";".join(f"{o_name.get(r,'?')}{r}" for r in sorted(o_res_all)),
          ref_res=";".join(f"{r_name.get(r,'?')}{r}" for r in sorted(r_res_all)),
          shared_res=";".join(f"{r_name.get(r,'?')}{r}" for r in sorted(shared))))
      for rn, nm, el, le, d in o_pol_all:
          detail.append(dict(target=t, who="우리", res=f"{nm}{rn}", prot_atom=el, lig_atom=le, dist=d))
      for rn, nm, el, le, d in r_pol_all:
          detail.append(dict(target=t, who="대리정답", res=f"{nm}{rn}", prot_atom=el, lig_atom=le, dist=d))
      print(f"  {t}: 우리 자리 [{rows[-1]['our_sites']}] / 정답 자리 [{rows[-1]['ref_sites']}] "
            f"| 공유 {len(shared)}/{len(r_res_all)} | 공식 RMSD {rows[-1]['submitted_rmsd_official']} A")
  
  pd.DataFrame(rows).to_csv(f"{OUT}/F_interactions.csv", index=False)
  pd.DataFrame(copies).to_csv(f"{OUT}/F_copy_sites.csv", index=False)
  pd.DataFrame(detail).to_csv(f"{OUT}/F_contact_detail.csv", index=False)
  print(f"\n저장: F_interactions.csv ({len(rows)}행), F_copy_sites.csv ({len(copies)}행), "
        f"F_contact_detail.csv ({len(detail)}행)")


if __name__ == "__main__":
    _run()
