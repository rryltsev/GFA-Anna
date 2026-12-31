"""Offline review of all 96 Cu-Ni-Zr runs. Never change the source QC disposition."""
import gzip
import json
import math
from statistics import fmean, variance, stdev
from snapshot_io import table, keyed, require
from check_cn_r06 import BASE, ELEMENTS, PILOT, REFS, check_cn
from windows_r07 import enthalpy, verify_windows
from build_r06 import counts, close

STAMP = "20261231T210808Z"
FINAL = BASE+"final/"
QC = BASE+"snapshots/"+STAMP+"/qc/"
IDS = [str(i) for i in range(657,686)]
SHORT = { "temperature_K":"T", "density_g_cm3":"rho", "h":"H", "pressure_bar":"p" }


def check_blocks(data,stats):
    n,w = stats["blocks"],stats["block_frames"]
    require(n>=8 and n%2==0 and w==len(data)//n,"block size")
    start = (len(data)-n*w)//2
    blocks = [fmean(data[i:i+w]) for i in range(start,start+n*w,w)]
    first,last = blocks[:n//2],blocks[n//2:]
    delta = fmean(last)-fmean(first)
    z = delta/math.sqrt((variance(first)+variance(last))/(n//2))
    sem1 = stdev(blocks)/math.sqrt(n)
    sem2 = stdev((x+y)/2 for x,y in zip(blocks[::2],blocks[1::2]))/math.sqrt(n//2)
    for key,v in zip(("mean","sem","sem_2block","difference_halves"),(fmean(data),sem1,sem2,delta)):
        require(close(v,stats[key]),key)
    return z,max(sem1,sem2)


def validate(data,meta,reported,results):
    k,m = meta["state_id"],meta["replica"]
    require(len(data)==3000 and (k,m) not in results,(k,m))
    raw = reported[k,m]
    mass = sum(x*y for x,y in zip(meta["counts"],(63.546,58.6934,91.224)))
    readings = {"h":enthalpy(data),
                "density_g_cm3":[mass*1.6605390666/float(r["V_A3"]) for r in data],
                "temperature_K":[float(r["T_K"]) for r in data],
                "pressure_bar":[float(r["p_bar"]) for r in data]}
    targets = {"temperature_K":1566,"pressure_bar":1.01325}
    checks = dict(id=k,replica=m)
    flags = []
    for label,dataset in readings.items():
        stat = meta[label]
        z,se = check_blocks(dataset,stat)
        tag = SHORT[label]
        if label!="pressure_bar":
            require(close(raw[tag+"_mean"],stat["mean"]) and close(raw[tag+"_ratio"],z)
                    and close(raw[tag+"_delta"],stat["difference_halves"]),(k,m,label))
        checks[tag+"_mean"] = round(stat["mean"],9)
        checks[tag+"_SEM"] = round(se,9)
        checks[tag+"_drift_over_SE"] = round(z,6)
        if abs(z)>3:
            flags.append(label+":drift")
        if label in targets:
            offset = (stat["mean"]-targets[label])/se
            checks[tag+"_offset_over_SE"] = round(offset,6)
            if abs(offset)>3:
                flags.append(label+":off_target")
    checks["flags"] = "|".join(flags)
    require(checks["flags"]==raw["flags"]=="|".join(meta["flags"]),(k,m,flags,raw["flags"]))
    results[k,m] = checks
    return flags


def thermal(s):
    s.read("chapter1/umt/qc/thermo_stats.py")
    q = json.loads(s.read(QC+"qc.json"))
    meta = {(r["state_id"],r["replica"]):r for r in q["replicas"]}
    reported = {(r["id"],int(r["replica"])):r for r in s.rows(FINAL+"blocks96.csv")}
    require(set(meta)==set(reported)=={(k,m) for k in IDS+list(REFS) for m in (1,2,3)}
            and len({r["seed"] for r in meta.values()})==len({r["production_sha256"] for r in meta.values()})==96,
            "independent starts")
    results = {}
    for k in PILOT:
        rows = table(gzip.decompress(s.read("chapter1/umt/final_review/production/"+k+".csv.gz")))
        for m in (1,2,3):
            flags = validate([r for r in rows if r["replica"]==str(m)],meta[k,m],reported,results)
            require(not flags,(k,m))
    states,summary = check_cn(s.read,keyed(s.rows(s.old+"external_1566.csv"),32),STAMP,
                              check_thermal=lambda d,r:validate(d,r,reported,results))
    summary.update(verify_windows(s,states,STAMP))
    require(len(results)==96 and summary["complete"]==96 and summary["extension_steps"]==6240000 and
            summary["block_tests"]==624 and summary["pair_tests"]==78 and summary["pair_review"]==["664"]
            and set(summary["completed_flags"])=={"673/r3","674/r3","681/r1","682/r1","682/r2"},"QC")
    s.save("thermal96.csv",[results[k] for k in sorted(results)])
    summary["total_thermo_rows"]=288000
    return states,summary,q,results


def structural(s):
    spatial = {(r["id"],r["replica"]):r for r in s.rows(FINAL+"spatial/spatial.csv")}
    require(len(spatial)==78,"spatial")
    s.read(FINAL+"spatial/README.md")
    for r in s.rows(BASE+"verified/replicas.csv"):
        k,m = r["id"],r["replica"]
        a = spatial[k,m]
        require(not r["warnings"] and a["initial_cluster"]=="800" and int(a["max_cluster_1_80"])<=3 and
                a["max_cluster"]==r["max_cluster"] and int(a["max_cluster"])<=2 and
                close(a["MSD10_A2"],r["MSD10_A2"]) and 0<float(a["MSD1_A2"])<float(a["MSD5_A2"])<
                float(a["MSD10_A2"]) and a["elements_MSD_rising"]=="3",(k,m))
    return spatial


def compare(s,states,summary,results,ledger,refs):
    spatial = structural(s)
    s.read(FINAL+"README.md")
    s.read(FINAL+"replay.py")
    chapter = "chapter1/audit/ChapterComparison/"
    require(s.read(FINAL+"models29.csv")==s.read(chapter+"input/models29.csv"),"chapter inputs")
    models = keyed(s.rows(FINAL+"models29.csv"),29)
    cells = keyed(s.rows(chapter+"results/cell51.csv"),51,"code")
    sensitivity = keyed(s.rows(FINAL+"sensitivity.csv"),29)
    lookup = keyed(states,32)
    out = []
    for dep in REFS:
        refs[dep]["status"]="external_1566_only"
        require(lookup[dep]["complete"]==3 and lookup[dep]["local_launch"]=="no",dep)
    for k in IDS:
        a,r,b,sen = models[k],lookup[k],ledger[k],sensitivity[k]
        code = a["code"]
        c = cells[code]
        comp = {e:int(a["N_"+e]) for e in ELEMENTS}
        require(r["code"]==b["code"]==code==f"CN-4.{int(k)-653:02d}" and
                a["T_K"]==b["T_K"]==c["T"]=="1566" and r["local_launch"]=="no" and r["complete"]==3
                and b["requires_refs"]==r["requires_refs"] and c["old_T_md"]=="1568" and
                c["archive_id"]==k and c["coord"]=="cell800" and counts(c["counts"])==comp and
                close(a["experiment"],b["H_kJ_mol"]) and close(a["experiment"],c["reference"]) and
                all(close(c[field],a[name]) for field,name in (("GRACE","GRACE"),("SEM","SEM_GRACE"),
                    ("CALPHAD","CALPHAD_A"),("M","M_V2_Muggianu"),("RK","RK"))) and
                close(a["GRACE"],r["GRACE"]) and close(r["SEM"],a["SEM_GRACE"]) and
                close(sen["GRACE"],r["GRACE"]),k)
        for j,e in enumerate(ELEMENTS,1):
            require(comp[e]==int(r["N_"+e])==int(b["n"+str(j)]) and b["el"+str(j)]==e and
                    close(a["x_"+e+"_cell"],comp[e]/800) and close(a["x_"+e+"_nominal"],b["x"+str(j)]),k)
        flags = [results[k,m]["flags"] for m in (1,2,3)]
        flagged = any(flags)
        require(bool(a["thermal_flags"])==flagged and a["thermal_flags"]==c["thermal_flags"],k)
        h = [results[k,m]["H_mean"] for m in (1,2,3)]
        omit = max(abs(v-fmean(h))/2 for v in h)
        require(close(omit,sen["max_omit_alloy"]) and float(a["SEM_GRACE"])<.5,k)
        action = "retain_flagged" if flagged else "retain"
        b.update(action="external_complete",note=("При 1566 К три старта. Сохранить с предупреждением. "
                 "Исключить только при проверке чувствительности на 25 составах." if flagged else
                 "При 1566 К три старта. Сохранить для сравнения. Местный повтор не требуется."))
        r.update(final_review=action,thermal_flags=a["thermal_flags"])
        record = dict(id=k,code=code,T_K=1566,N_Cu=comp["Cu"],N_Ni=comp["Ni"],N_Zr=comp["Zr"],
                      experiment=a["experiment"],GRACE=a["GRACE"],SEM=a["SEM_GRACE"],
                      residual=a["GRACE_minus_exp"],flags_r1=flags[0],flags_r2=flags[1],flags_r3=flags[2],
                      shift_last15=sen["shift_15ps"],max_omit_alloy=sen["max_omit_alloy"],
                      max_omit_with_refs=sen["max_omit_alloy_and_refs"],include_29="yes",
                      include_25="no" if flagged else "yes",action=action,local_launch="no")
        out.append(record)
    for dep in REFS:
        lookup[dep].update(final_review="shared_reference",thermal_flags="")
    s.save("external_1566.csv",states)
    s.save("comparison29.csv",out)
    summary.update(flagged_ids=[r["id"] for r in out if r["include_25"]=="no"],
                   extension_structural_reviews=len(spatial),final_alloys=len(out),local_repeats=0)
    return models,sensitivity


def metrics(s,q,models,sensitivity):
    """Apply a common window to each alloy and its three pure references.
    The bias SEM describes MD sampling only, conditional on fixed experimental points.
    """
    cov = keyed([r for r in s.rows(QC+"covariance.csv") if r["method"]=="sem"],29,"state_id")
    x = {k:[float(a["x_"+e+"_cell"]) for e in ELEMENTS] for k,a in models.items()}
    for k in IDS:
        for j in IDS:
            shared = sum(x[k][i]*x[j][i]*q["states"][dep]["sem"]**2 for i,dep in enumerate(REFS))
            var = shared+(q["states"][k]["sem"]**2 if k==j else 0.)
            require(close(cov[k][j],var,1e-9) and close(cov[k][j],cov[j][k],1e-9),(k,j))
    scores = s.rows("chapter1/audit/ChapterComparison/results/scores.csv")
    final = s.rows(FINAL+"metrics.csv")
    names = {"GRACE":"GRACE","RK":"RK","M_V2_Muggianu":"M","CALPHAD_A":"CALPHAD"}
    output = []
    for name,label,ids in (("all29","T_CN29",IDS),
                           ("no_primary_thermal_flags","T_CN25",[k for k in IDS if not models[k]["thermal_flags"]])):
        n = len(ids)
        bias_se = math.sqrt(sum(float(cov[i][j]) for i in ids for j in ids))/n
        for model,field in names.items():
            for w in ((30,25,20,15,10) if model=="GRACE" else (30,)):
                err = [float(models[k][model] if w==30 else sensitivity[k][f"tail_{w}ps"])
                       -float(models[k]["experiment"]) for k in ids]
                mae,rmse,bias = fmean(map(abs,err)),math.sqrt(fmean(x*x for x in err)),fmean(err)
                if w==30:
                    a, = [r for r in final if r["sample"]==name and r["method"]==model]
                    b, = [r for r in scores if r["selection"]==label and r["system"]=="ALL" and r["method"]==field]
                    require(int(a["n"])==int(b["n"])==n and all(close(v,a[key]) and close(v,b[col])
                        for v,key,col in ((mae,"MAE","mae_rows"),(rmse,"RMSE","rmse"),(bias,"bias","bias"))),model)
                output.append(dict(selection=label,n=n,model=model,tail_ps=w if model=="GRACE" else "",
                                   MAE=round(mae,7),RMSE=round(rmse,7),bias=round(bias,7),
                                   bias_SEM_MD=round(bias_se,7) if model=="GRACE" and w==30 else ""))
    s.save("model_windows.csv",output)
