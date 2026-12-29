"""Table: source of rows of the XYZ certificate and of the second YZ certificate -> comparison on XYZ data, from the logs."""
import json, re, collections, os, glob
L=lambda n: [x for f in sorted(glob.glob("logs/"+n)+glob.glob("logs/"+n.replace(".log","-*.log"))) for x in open(f).read().split("\n")]
res=collections.defaultdict(list)     # (file,line) -> list of (program, compared, deviation, data)
def add(f,l,prog,n,dev,data): res[f,int(l)].append((prog,int(n),float(dev),data))
for log,prog,data in (("base_eq_XYZ.log","base/t_eq.py","164 covering graphs"),("base_pos_XYZ.log","base/t_pos.py","covering graphs 0-39"),("base_gram_XYZ.log","base/t_gram.py","covering graphs 0-39"),
                      ("base_pos_XYZ2.log","base/t_pos.py","covering graphs 40-163"),("base_gram_XYZ2.log","base/t_gram.py","covering graphs 40-163")):
    for x in L(log):
        m=re.match(r"\('(\S+\.py)', (\d+)\) (?:rows|blocks) (\d+) nonzero (\d+) .*max rel (\S+)(.*)",x)
        if m:
            nof=re.search(r"no formula (\d+)",m[6]); 
            if nof and int(nof[1]): add(m[1],m[2],prog+" (no formula)",0,0,data); continue
            add(m[1],m[2],prog,m[4],m[5],data)
nb=collections.defaultdict(lambda:[0,0.0,0])
for x in L("nb_rows_XYZ.log"):
    m=re.match(r"\s+(\S+\.py):([\d/]+)(?: \((E|P sign)\))?\s+(\d+) entries\s+max rel\. deviation (\S+)",x)
    if m:
        for l in m[2].split("/"): a=nb[m[1],l]; a[0]+=int(m[4]); a[1]=max(a[1],float(m[5])); a[2]+=1
for (f,l),a in nb.items(): add(f,l,"neighbors/compare.py",a[0],a[1],f"{a[2]} graphs")
for log,data in (("swapped_XYZ.log","20 graphs g_7"),("swapped_XYZ_cov.log","60 covering graphs")):
    for x in L(log):
        m=re.match(r"(\S+\.py):(\d+) (\w) rows (\d+) nonzero (\d+) entries (\d+) dev (\S+)",x)
        if m: add(m[1],m[2],"swapped/compare.py",m[5],m[7],data)
for log,data in (("spectral_smoke.log","1 graph"),("spectral_XYZ.log","8 graphs g_7"),("spectral_XYZ_cov.log","40 covering graphs")):
    on=False
    for x in L(log):
        if x.startswith("TOTAL"): on=True; continue
        m=re.match(r"(\S+\.py):(\d+) (\d+) (\d+) (\S+)",x)
        if m and on: add(m[1],m[2],"spectral/t_area.py",m[4],m[5],data)
        m=re.match(r"   (\S+\.py):(\d+) (\d+) (\S+)$",x)
        if m: add(m[1],m[2],"spectral/t_area.py (equations)",m[3],m[4],data)
for log,data in (("simplex_XYZ.log","40 graphs g_7"),("simplex_XYZ_cov.log","118 covering graphs")):
    T="\n".join(L(log)); bad=re.search(r"total mismatches (\d+)",T); err=max([float(z) for z in re.findall(r"max error (\S+)",T)] or [9])
    assert not bad or bad[1]=="0",log
    for m in re.finditer(r"\('(\S+\.py)', (\d+)\) forms (\d+) nonzero at least once (\d+) comparisons (\d+) with nonzero terms (\d+)",T): add(m[1],m[2],"simplex/run_case.py",m[6],err,data)
TR={"check_lists":[("joint_triples.py",None),("joint_triples_outside.py",None)],"check_cycles":[("joint_triples_cycles.py",None)],"check_stars":[("joint_triples_stars.py",None)],
    "check_amplitude":[("joint_triples_amplitude.py",None)],"check_paths":[("joint_triples_paths.py",None)],"check_private":[("joint_triples_private.py",None)],
    "check_threshold":[("joint_triples_threshold.py",None)],"check_witness":[("joint_triples_witness.py",None)],"check_packing":[("joint_triples_packing.py",None)],
    "check_defect_pair":[("joint_defect_pair.py",None)],"check_defect":[("review_joint_defect.py",None)],"check_frame":[("review_joint_frame.py",None)],
    "check_total":[("review_joint_total.py",None)],"check_wedge":[("review_joint_wedge.py",None)],"check_centered":[("review_joint_centered.py",None)],"check_marks":[("joint_five_marks.py",None)],"check_contacts":[("joint_five_marks.py","contacts")]}
tr=collections.defaultdict(list)
for log,data in (("triples_XYZ.log","40 graphs g_7"),("triples_XYZ_cov.log","60 covering graphs")):
    for x in L(log):
        m=re.match(r"(check_\w+)\s+comparisons\s+(\d+) nonzero\s+(\d+) largest (\S+) failed (\d+)",x)
        if m:
            assert m[5]=="0",x
            for f,t in TR[m[1]]:
                if t is None: tr[f].append(("triples/"+m[1],int(m[3]),float(m[4]),data))
for x in L("variance_XYZ.log"):
    m=re.match(r"joint_list_variance.py:57 / :58 comparisons (\d+) largest \[np.float64\((\S+)\), np.float64\((\S+)\)\]",x)
    if m: add("joint_list_variance.py",57,"rest: xyz_variance.py",m[1],m[2],"8 graphs g_7"); add("joint_list_variance.py",58,"rest: xyz_variance.py",16,m[3],"8 graphs g_7")
KT={"population block":("joint_population.py",72),"centre block":("joint_population.py",74),"population cuts":("joint_population.py",88),"edge total rows":("joint_edge_totals.py",126)}
for log,data in (("types_XYZ.log","6 graphs"),("types_XYZ_more.log","40 graphs"),("types_XYZ_double.log","19 graphs with a double five")):
    for x in L(log):
        m=re.match(r"\s+(\D+?) (\d+) largest deviation (\S+)",x)
        if m and m[1] in KT: add(*KT[m[1]],"types/test_rows.py",m[2],m[3],data)
        if m and m[1]=="presence":
            for l in (131,134,138,140): add("joint_five.py",l,"types/test_rows.py",m[2],m[3],data)
fl=collections.defaultdict(lambda:[0,0.0,0])
for x in L("floors_rows_XYZ.log"):
    if x.startswith("rows compared"):
        for m in re.finditer(r"\('(\S+\.py)', (\d+)\): \((\d+), ([\d.e+-]+)\)",x): a=fl[m[1],int(m[2])]; a[0]+=int(m[3]); a[1]=max(a[1],float(m[4])); a[2]+=1
    m=re.match(r"projected blocks matched (\d+) of (\d+) entries (\d+) max dev (\S+)",x)
    if m: a=fl["joint_strength.py",58]; assert m[1]==m[2]; a[0]+=int(m[3]); a[1]=max(a[1],float(m[4])); a[2]+=1
    m=re.match(r"projected equations (\d+) expected (\d+) max residual (\S+)",x)
    if m: a=fl["joint_strength.py",67]; a[0]+=int(m[1]); a[1]=max(a[1],float(m[3])); a[2]+=1
for (f,l),a in fl.items(): add(f,l,"floors/ev_claims.py",a[0],a[1],f"{a[2]} graphs")
for x in L("floors_all.log"):
    m=re.match(r"\('(\S+\.py)', (\d+)\) (\d+) max dev (\S+)",x)
    if m: add(m[1],m[2],"floors/ev_all.py",m[3],m[4],"all 2420 types, random values")
for x in L("corr_XYZ.log"):
    m=re.match(r"XYZ graphs (\d+) left out because of a forbidden block (\d+) rows compared (\d+) largest difference (\S+)",x)
    if m: add("joint_corr_any.py",91,"simplex/corr.py",m[3],m[4],m[1]+" graphs (g_7, covering)")
res["unequal.py",110]=res.get(("unequal.py",106),[])      # same statement, first line and line of the call
res["joint_simplex.py",95]=[("form is one coordinate (norm or energy) with coefficient 1, asserted in simplex/run_case.py",294,0.0,"structure")]
res["joint_cert.py",64]=[("form 1 +- x, structure only; |x| <= 1 in types/test_bounds.py and in the text",3880,0.0,"structure")]
S=json.load(open("sources.json")); out=[]; miss=[]
for area in ("base","spectral","swapped","neighbors","simplex","floors","types","triples","?"):
    for name,u,v in S[area]:
        f,l=re.match(r"(\S+?\.py):(\d+)",name).groups(); r=res.get((f,int(l))) or tr.get(f)
        if not r or all("no formula" in z[0] for z in r): miss.append((area,name,u,v)); r=r or []
        n=sum(z[1] for z in r); d=max([z[2] for z in r] or [0]); progs=sorted({z[0] for z in r}); data=sorted({z[3] for z in r})
        out.append((area,name,u,v,"; ".join(progs),"; ".join(data),n,d))
json.dump(out,open("table.json","w"),indent=0)
print("sources",len(out),"without comparison",len(miss)); 
for m in miss: print("  ",m)
zero=[o for o in out if o[6]==0 and (o[0],o[1],o[2],o[3]) not in miss]; print("compared only with value zero:",len(zero)); 
for z in zero: print("  ",z)
print("largest deviations:"); 
for o in sorted(out,key=lambda z:-z[7])[:12]: print("  ",o[1],o[6],f"{o[7]:.1e}")

# grouped table for the report
g=collections.OrderedDict()
for area,name,u,v,progs,data,n,d in out:
    f,l=re.match(r"(\S+?\.py):(\d+)",name).groups(); k=(area,f,progs,data)
    a=g.setdefault(k,[[],0,0.0]); a[0].append(int(l)); a[1]=max(a[1],n) if f in tr else a[1]+n; a[2]=max(a[2],d)
with open("table_grouped.md","w") as h:
    h.write("| source file: lines | program | data (XYZ model, full list of 2420 types) | values compared (nonzero) | largest deviation |\n|---|---|---|---|---|\n")
    for (area,f,progs,data),a in g.items(): h.write(f"| {f}: {', '.join(map(str,sorted(a[0])))} | {progs} | {data} | {a[1]} | {a[2]:.0e} |\n")
with open("table_full.txt","w") as h:
    h.write("area | source | XYZ: rows with nonzero multiplier / rows | second YZ | program | data | values | largest deviation\n")
    for o in out: h.write(f"{o[0]} | {o[1]} | {o[2][0]}/{o[2][1]} | {'-' if o[3] is None else '%d/%d'%tuple(o[3])} | {o[4]} | {o[5]} | {o[6]} | {o[7]:.1e}\n")
print("groups",len(g))
