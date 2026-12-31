"""Verify the published Cu-Ni-Zr window tests and compare independent starts.
No mixing enthalpies or acceptance decisions for partial triplets.
"""
import gzip
import json
from math import hypot, sqrt
from statistics import fmean, variance
from snapshot_io import require, table, keyed
from check_cn_r06 import BASE, ELEMENTS, near


def enthalpy(rows):
    require([int(r["step"]) for r in rows]==list(range(50010,80001,10)),"production interval")
    return [((float(r["Ekin_eV"])+float(r["Epot_eV"]))*96.48533212331+
             float(r["V_A3"])*6.02214076e-5*1.01325)/800 for r in rows]


def halves(values,width):
    n = 1500//width
    start = 1500-n*width
    means = [fmean(values[i:i+width]) for i in range(start,3000-start,width)]
    a,b = means[:n],means[n:]
    d = fmean(b)-fmean(a)
    se = sqrt((variance(a)+variance(b))/n)
    return d,se,d/se


def verify_windows(s,external,snapshot):
    states = keyed(external,32)
    records = json.loads(s.read(BASE+"snapshots/"+snapshot+"/qc/qc.json"))["replicas"]
    meta = {(r["state_id"],str(r["replica"])):r for r in records
            if r["origin"]=="extension" and r["status"]=="complete"}
    path = BASE+"verified/"
    checks = s.rows(path+"block_checks.csv")
    grid = {(r["id"],r["replica"],round(float(r["block_ps"])*100)):r for r in checks}
    rows = s.rows(path+"windows.csv")
    require(len(checks)==len(grid)==8*len(rows)==8*len(meta),"block grid size")
    refs = {}
    for e in ELEMENTS:
        ref = table(gzip.decompress(s.read("chapter1/umt/final_review/production/REF-"+e+"-1566.csv.gz")))
        hs = [enthalpy([r for r in ref if r["replica"]==str(m)]) for m in (1,2,3)]
        refs[e] = {w:fmean(fmean(h[-100*w:])-fmean(h) for h in hs) for w in (10,15,20,25)}
    remaining = set(meta)
    flags = {}
    for r in rows:
        k,m = r["id"],r["replica"]
        remaining.remove((k,m))
        a = meta[k,m]
        require(r["code"]==states[k]["code"] and r["thermal_flags"]=="|".join(a["flags"])
                and not r["phase_flags"],(k,m))
        raw = table(gzip.decompress(s.read(path+f"{k}_r{m}_production.csv.gz")))
        h = enthalpy(raw)
        mass = sum(n*el for n,el in zip(a["counts"],(63.546,58.6934,91.224)))
        rho = [mass*1.6605390666/float(p["V_A3"]) for p in raw]
        for label,values,field in (("H",h,"h"),("rho",rho,"density_g_cm3")):
            stat = a[field]
            near(fmean(values),stat["mean"],k)
            width = stat["block_frames"]
            near(width/100,r[label+"_width_ps"],k)
            for col,v in zip(("delta","SE","ratio"),halves(values,width)):
                near(v,r[label+"_"+col],k)
            ratios = []
            for width in (83,100,150,166,250,300,375,500):
                entry = grid[k,m,width]
                require(int(entry["blocks"])==2*(1500//width) and
                        int(entry["trim_each_end"])==1500%width,k)
                vals = halves(values,width)
                for col,v in zip(("delta","SE","ratio"),vals):
                    near(v,entry[label+"_"+col],k)
                ratios.append(abs(vals[-1]))
            near(min(ratios),r[label+"_abs_min"],k)
            near(max(ratios),r[label+"_abs_max"],k)
            require(sum(v>3 for v in ratios)==int(r[label+"_above3"]),k)
        for w in (10,15,20,25):
            diff = fmean(h[-100*w:])-fmean(h)
            ref = sum(n*refs[e][w]/800 for n,e in zip(a["counts"],ELEMENTS))
            near(diff,r[f"shift_fixed_ref_{w}"],k)
            near(diff-ref,r[f"shift_all_{w}"],k)
        if r["thermal_flags"] or int(r["H_above3"]) or int(r["rho_above3"]):
            flags[k+"/r"+m] = dict(H_over3=int(r["H_above3"]),rho_over3=int(r["rho_above3"]),
                                  shift_all_15=float(r["shift_all_15"]))
    require(not remaining,"window coverage")
    # A pair of runs in the same cell shares the same reference values, so the
    # difference of H is sufficient. This is not the uncertainty of the triplet.
    pairs = []
    windows = {(r["id"],r["replica"]):r for r in rows}
    for (k,m),b in sorted(meta.items()):
        for n in range(1,int(m)):
            if (k,str(n)) not in meta:
                continue
            a = meta[k,str(n)]
            require(a["counts"]==b["counts"] and a["seed"]!=b["seed"],k)
            res = dict(id=k,code=states[k]["code"],T_K=1566,start_A=n,start_B=m)
            for name,field in (("H_kJ_mol","h"),("rho_g_cm3","density_g_cm3")):
                left,right = a[field],b[field]
                delta = right["mean"]-left["mean"]
                se = hypot(*(max(x["sem"],x["sem_2block"]) for x in (left,right)))
                res.update({name+"_B_minus_A":round(delta,8),name+"_SE":round(se,8),
                            name+"_ratio":round(delta/se,5)})
            for w in (25,20,15,10):
                field = f"shift_all_{w}"
                diff = float(windows[k,m][field])-float(windows[k,str(n)][field])
                res[f"H_B_minus_A_last_{w}ps"] = round(b["h"]["mean"]-a["h"]["mean"]+diff,8)
            res["flags_A"],res["flags_B"] = "|".join(a["flags"]),"|".join(b["flags"])
            pairs.append(res)
    if pairs:
        s.save("start_pairs.csv",pairs)
    review = [p["id"] for p in pairs if max(abs(p["H_kJ_mol_ratio"]),abs(p["rho_g_cm3_ratio"]))>3]
    return dict(window_diagnostics=flags,block_tests=len(grid),pair_tests=len(pairs),
                pair_review=sorted(set(review)))
