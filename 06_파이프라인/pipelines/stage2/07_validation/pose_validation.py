import csv, os, sys, collections
import gemmi
try: sys.stdout.reconfigure(encoding="utf-8")
except Exception: pass
SEL=sys.argv[1]; REF=sys.argv[2]; CUT=2.8
ref=gemmi.read_structure(REF); ref.setup_entities()
refpoly=ref[0][0].get_polymer()
refzn=[at.pos for ch in ref[0] for res in ch for at in res if at.element.name=="Zn"]
out=os.path.join(os.path.dirname(SEL),"pose_validation.csv")
rows=[]; hisc={}; znd={}; ligd={}; total=0; err=0
for r in csv.DictReader(open(SEL,encoding="utf-8")):
    b=r["binder"]; cif=r.get("cif","")
    if not cif or not os.path.exists(cif): continue
    total+=1
    try:
        st=gemmi.read_structure(cif); st.setup_entities(); m=st[0]
        myzn=[at.pos for ch in m for res in ch for at in res if at.element.name=="Zn"]
        hc=0
        for zp in myzn:
            c=sum(1 for ch in m for res in ch if res.name=="HIS" for at in res
                  if at.name in ("ND1","NE2") and at.pos.dist(zp)<CUT)
            hc=max(hc,c)
        sup=gemmi.calculate_superposition(refpoly, m[0].get_polymer(),
              gemmi.PolymerType.PeptideL, gemmi.SupSelect.CaP)
        m.transform_pos_and_adp(sup.transform)
        myzn2=[at.pos for ch in m for res in ch for at in res if at.element.name=="Zn"]
        zdist=min((a.dist(z) for a in myzn2 for z in refzn), default=None)
        ligmin=1e9
        for ch in m:
            for res in ch:
                info=gemmi.find_tabulated_residue(res.name)
                if (info and info.is_amino_acid()) or res.name in ("HOH","WAT","DOD","H2O","ZN"): continue
                els=[at.element.name for at in res if at.element.name!="H"]
                if not any(e=="C" for e in els): continue
                for at in res:
                    if at.element.name!="H":
                        for z in refzn: ligmin=min(ligmin, at.pos.dist(z))
        rows.append([b,hc,round(sup.rmsd,2),sup.count,
                     round(zdist,2) if zdist is not None else "NA",
                     round(ligmin,2) if ligmin<1e9 else "NA"])
        hisc[b]=hc
        if zdist is not None: znd[b]=zdist
        if ligmin<1e9: ligd[b]=ligmin
    except Exception as e:
        err+=1; rows.append([b,"ERR","","","",str(e)[:40]])
with open(out,"w",newline="",encoding="utf-8") as f:
    w=csv.writer(f); w.writerow(["binder","his_coord","sup_rmsd","sup_nca","our_zn_to_ref_zn","lig_to_ref_zn"]); w.writerows(rows)
print(f"binder {total}개 분석(에러 {err}) -> {out}\n")
print("① Zn-His 배위 (우리 Zn이 활성부위에 놓였나):")
bc=collections.Counter(hisc.values())
for k in sorted(bc): print(f"   His {k}개 배위: {bc[k]}")
print(f"   His>=2: {sum(1 for v in hisc.values() if v>=2)}/{total}\n")
print("② 우리 Zn ↔ 3P24 Zn (co-folding Zn이 crystal 활성부위와 맞나):")
b2=collections.Counter()
for d in znd.values(): b2["<2A 일치" if d<2 else "2-5A" if d<5 else ">5A 어긋남"]+=1
for k in ["<2A 일치","2-5A",">5A 어긋남"]: print(f"   {k}: {b2.get(k,0)}")
print("\n③ 리간드 ↔ 3P24 Zn 최소거리 (독립 anchor 기준):")
b3=collections.Counter()
for d in ligd.values(): b3["<5A 활성부위" if d<5 else "5-8A" if d<8 else "8-15A" if d<15 else ">15A exosite"]+=1
for k in ["<5A 활성부위","5-8A","8-15A",">15A exosite"]: print(f"   {k}: {b3.get(k,0)}")
