"""
대리 정답(1등 팀 제출 구조) 기반 포즈 비교 유틸리티.

CASP17은 정답 구조를 공개하지 않았다. 그래서 각 타겟에서 **가장 좋은 점수를 받은 팀의
제출 구조**를 대리 정답으로 쓴다. 그 팀의 공식 BiSyRMSD 가 곧 대리 정답의 오차다.

BiSyRMSD 와 같은 방식으로 비교한다:
  1) 대리 정답 리간드에서 4 A 안의 residue 를 결합부위로 정의
  2) 그 residue 들의 CA 로 Kabsch 중첩
  3) 리간드 원자 RMSD

★ 원자 대응: 대리 정답(molblock)과 우리 구조(cif)의 원자 순서가 다를 수 있다.
  결합 정보 없이도 되도록, **같은 원소끼리 최적 대응**(Hungarian)을 찾는다.
  이는 분자 대칭을 자동으로 처리하지만 RMSD 를 과소평가할 수 있다.
  그 오차 크기는 validate_proxy.py 가 공식값과 대조해 측정한다.
"""
import re
import numpy as np
from scipy.optimize import linear_sum_assignment
from itertools import permutations

COFACTORS = {"ZN", "SFG", "HOH"}


# ----------------------------------------------------------------- 파일 읽기
def read_casp_ligands(path):
    """CASP LG 포맷에서 리간드 copy 들을 읽는다. 보조분자(ZN 등)는 제외.

    반환: [(code, elements:list[str], coords:(N,3) ndarray), ...]
    """
    lines = open(path).read().splitlines()
    starts = [i for i, l in enumerate(lines) if l.startswith("LIGAND ")]
    out = []
    for k, s in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else len(lines)
        code = lines[s].split()[2] if len(lines[s].split()) > 2 else "?"
        if code.upper() in COFACTORS:
            continue
        block = lines[s:end]
        ci = next((i for i, l in enumerate(block)
                   if re.match(r"^\s*\d+\s+\d+\s+.*V2000\s*$", l)), None)
        if ci is None:
            continue
        natoms = int(block[ci][:3])
        els, xyz = [], []
        for l in block[ci + 1: ci + 1 + natoms]:
            xyz.append([float(l[0:10]), float(l[10:20]), float(l[20:30])])
            els.append(l[31:34].strip())
        keep = [i for i, e in enumerate(els) if e != "H"]       # 중원자만
        out.append((code, [els[i] for i in keep],
                    np.array(xyz, float)[keep]))
    return out


def read_pdb_atoms(path):
    """CASP TS 포맷(PDB)에서 원자를 읽는다.

    반환: (ca: dict resnum->xyz, heavy: list[(resnum, xyz)])
    """
    ca, heavy = {}, []
    for l in open(path):
        if not l.startswith("ATOM"):
            continue
        el = l[76:78].strip() or l[12:16].strip()[0]
        if el == "H":
            continue
        resnum = int(l[22:26])
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        heavy.append((resnum, xyz))
        if l[12:16].strip() == "CA":
            ca[resnum] = xyz
    return ca, heavy


def read_model_cif(path):
    """우리 생성 구조(cif)를 읽는다.

    반환: (ca: dict resnum->xyz, heavy: list[(resnum,xyz)],
           ligands: [(code, elements, coords), ...])  보조분자 제외
    """
    import gemmi
    st = gemmi.read_structure(path)
    st.setup_entities()
    ca, heavy, ligands = {}, [], []
    model = st[0]
    for ch in model:
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info and info.is_amino_acid():
                for at in res:
                    if at.element.name == "H":
                        continue
                    p = np.array([at.pos.x, at.pos.y, at.pos.z])
                    heavy.append((res.seqid.num, p))
                    if at.name == "CA":
                        ca[res.seqid.num] = p
            else:
                if res.name.upper() in COFACTORS:
                    continue
                els, xyz = [], []
                for at in res:
                    if at.element.name == "H":
                        continue
                    els.append(at.element.name)
                    xyz.append([at.pos.x, at.pos.y, at.pos.z])
                if els:
                    ligands.append((res.name, els, np.array(xyz, float)))
    return ca, heavy, ligands


# ----------------------------------------------------------------- 기하
def binding_site(ref_heavy, lig_coords_list, cutoff=4.0):
    """대리 정답 리간드에서 cutoff 안에 있는 residue 번호 집합."""
    L = np.vstack(lig_coords_list)
    nums = np.array([r for r, _ in ref_heavy])
    P = np.array([p for _, p in ref_heavy])
    d2 = ((P[:, None, :] - L[None, :, :]) ** 2).sum(-1)
    return set(nums[(d2 <= cutoff ** 2).any(axis=1)].tolist())


def kabsch(P, Q):
    """||U P + t - Q||^2 을 최소화하는 회전 U 와 평행이동 t."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    V, S, Wt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Wt.T @ V.T))
    U = Wt.T @ np.diag([1, 1, d]) @ V.T
    return U, qc - U @ pc


def _skeleton(els, coords, bonds=None):
    """원소 + 결합만 남긴 RDKit 분자(결합차수·전하·방향족성 무시).

    bonds 가 없으면 좌표로부터 연결성을 추정한다.
    """
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    from rdkit.Geometry import Point3D

    rw = Chem.RWMol()
    for e in els:
        rw.AddAtom(Chem.Atom(e))
    conf = Chem.Conformer(len(els))
    for i, (x, y, z) in enumerate(coords):
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    m = rw.GetMol()
    m.AddConformer(conf, assignId=True)
    if bonds is None:
        try:
            rdDetermineBonds.DetermineConnectivity(m)
        except Exception:
            return None
    else:
        rw = Chem.RWMol(m)
        for i, j in bonds:
            if rw.GetBondBetweenAtoms(i, j) is None:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
        m = rw.GetMol()
    for b in m.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in m.GetAtoms():
        a.SetIsAromatic(False)
        a.SetFormalCharge(0)
        a.SetNoImplicit(True)
    try:
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_SYMMRINGS |
                         Chem.SanitizeFlags.SANITIZE_ADJUSTHS)
    except Exception:
        pass
    return m


def graph_rmsd(mol_ref, A, mol_mdl, B, max_matches=20000):
    """분자 그래프 동형사상을 모두 시도한 **대칭 보정 RMSD**.

    A, B 는 각 분자의 원자 순서에 대응하는 좌표. 매칭 실패 시 None.
    """
    if mol_ref is None or mol_mdl is None or len(A) != len(B):
        return None
    ms = mol_mdl.GetSubstructMatches(mol_ref, uniquify=False,
                                     useChirality=False, maxMatches=max_matches)
    if not ms:
        return None
    best = None
    for m in ms:
        if len(m) != len(A):
            continue
        d = A - B[list(m)]
        v = float(np.sqrt((d * d).sum() / len(A)))
        if best is None or v < best:
            best = v
    return best


def hungarian_rmsd(els_a, A, els_b, B):
    """같은 원소끼리 최적 대응을 찾아 RMSD 계산. 원자 수가 다르면 None."""
    if len(A) != len(B) or sorted(els_a) != sorted(els_b):
        return None
    n = len(A)
    cost = ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
    big = cost.max() * 1000 + 1e6
    for i, ea in enumerate(els_a):                 # 다른 원소끼리는 금지
        for j, eb in enumerate(els_b):
            if ea != eb:
                cost[i, j] = big
    r, c = linear_sum_assignment(cost)
    if cost[r, c].max() >= big:
        return None
    return float(np.sqrt(cost[r, c].sum() / n))


def pose_rmsd(ref_ca, ref_ligs, mdl_ca, mdl_ligs, site):
    """대리 정답 대비 모델 리간드의 RMSD.

    반환: (best_rmsd_overall, per_ref_copy_best:list, n_matched_ca)
      - copy 가 여러 개면 모든 대응(순열)을 시도해 총합이 최소인 배정을 택한다.
    """
    common = sorted(site & set(ref_ca) & set(mdl_ca))
    if len(common) < 3:
        return None, [], 0
    P = np.array([mdl_ca[i] for i in common])
    Q = np.array([ref_ca[i] for i in common])
    U, t = kabsch(P, Q)

    moved = [(e, (U @ c.T).T + t) for _, e, c in mdl_ligs]
    refs = [(e, c) for _, e, c in ref_ligs]

    # 그래프 동형사상용 골격 분자 (좌표는 분자마다 고정이므로 한 번만 만든다)
    ref_mols = [_skeleton(e, c) for e, c in refs]
    mdl_mols = [_skeleton(e, c) for e, c in moved]

    # ref copy x mdl copy RMSD 행렬
    M = np.full((len(refs), len(moved)), np.nan)
    for i, (er, cr) in enumerate(refs):
        for j, (em, cm) in enumerate(moved):
            v = graph_rmsd(ref_mols[i], cr, mdl_mols[j], cm)
            if v is None:                       # 연결성 추정 실패 시에만 대체
                v = hungarian_rmsd(er, cr, em, cm)
            if v is not None:
                M[i, j] = v
    if np.all(np.isnan(M)):
        return None, [], len(common)

    per_ref = [float(np.nanmin(M[i])) if not np.all(np.isnan(M[i])) else None
               for i in range(len(refs))]

    # 총합 최소 배정 (copy 수가 작으므로 순열 탐색)
    best = None
    nr, nm = M.shape
    if nm >= nr:
        for perm in permutations(range(nm), nr):
            vals = [M[i, perm[i]] for i in range(nr)]
            if any(np.isnan(v) for v in vals):
                continue
            s = float(np.mean(vals))
            if best is None or s < best:
                best = s
    if best is None:
        best = float(np.nanmin(M))
    return best, per_ref, len(common)
