"""Ag-Li-Sb, 980 K. Minimize the binary Gibbs functions and check the projected liquid.
All three components are referenced to their pure liquids. No solid phase is modelled.
"""
from functools import lru_cache
from math import fsum, log, hypot
from snapshot_io import require, keyed
from build_r06 import counts, close

AG = "chapter1/audit/Remaining/AgLiSb/"
ELEMENTS = ("Ag","Li","Sb")
R = 8.31446261815324


def xlogx(x):
    return x*log(x) if x > 0. else 0.


def minimum(fun, upper):
    """Coarse bracketing including the endpoints, then refine each candidate basin."""
    edge = [upper*2.**(-n) for n in range(8,49)]
    grid = sorted({i*upper/96 for i in range(97)} | set(edge) | {upper-x for x in edge})
    vals = list(map(fun,grid))
    best = min(vals)
    for i in range(1,len(grid)-1):
        if vals[i] > min(vals[i-1],vals[i+1]):
            continue
        a,b = grid[i-1],grid[i+1]
        for _ in range(62):
            u,v = (2*a+b)/3,(a+2*b)/3
            if fun(u)<fun(v):
                b = v
            else:
                a = u
        best = min(best,fun((a+b)/2))
    require(best < min(vals[0], vals[-1]), "check boundary of binary minimum")
    return best


def model(s):
    bp = s.rows(AG+"followup/input/AgLi_Wang2014.csv")
    require([r["pair"] for r in bp]==["constant","AgAg","LiLi"] and
            [r["power"] for r in bp]==["0","1","2"] and
            all(r[k]=="6" for r in bp for k in ("Z_AA","Z_AB_A","Z_AB_B","Z_BB")),"Wang")
    sgte = s.rows(AG+"input/sgte.csv")
    agsb = [r for r in sgte if r["source"]=="AgSb-07Zor.tdb"]
    lisb = [r for r in sgte if r["source"]=="LiSb-17Li.tdb"]
    require(len(agsb)==3 and len(lisb)==6 and lisb[0]["left"]=="LI3SB","SGTE terms")

    def param(r,t):
        return float(r["a"])+t*(float(r["b"])+float(r["c"])*log(t))

    @lru_cache(None)
    def binary(ij,x,t):
        # Return G_ex in J/mol atoms. Solve for amounts, not coordination fractions.
        y = 1-x
        ideal = R*t*(xlogx(x)+xlogx(y))
        if ij==(0,1):
            a,b,c = [float(r["a_J_mol"])+float(r["b_J_mol_K"])*t for r in bp]

            def wang(n):
                aa,bb,ab = x-n/6,y-n/6,n/3
                phi = fsum(map(xlogx,(aa,bb,ab)))-ab*log(2)
                return 3*R*t*phi-6*ideal+n*(a+b*aa+c*bb**2)/2
            return minimum(wang,6*min(x,y))
        if ij==(0,2):
            return x*y*fsum(param(r,t)*(x-y)**int(r["k"]) for r in agsb)
        coeff = [(r["left"],r["right"],int(r["k"]),param(r,t)) for r in lisb[1:]]
        gf = param(lisb[0],t)

        def associate(z):
            n = 1-3*z
            p = {"LI":(x-3*z)/n,"SB":(y-z)/n,"LI3SB":z/n}
            g = fsum(p[i]*p[j]*(p[i]-p[j])**k*v for i,j,k,v in coeff)
            return z*gf+n*(g+R*t*fsum(map(xlogx,p.values())))-ideal
        return minimum(associate,min(x/3,y))

    @lru_cache(None)
    def mixing(a,l,t=980.):
        x = (a,l,1-a-l)
        require(min(x)>0,x)
        terms = [R*t*fsum(map(xlogx,x))]
        for i,j in ((0,1),(0,2),(1,2)):
            q = round((1+x[i]-x[j])/2,13)  # share identical grid projections
            terms.append(x[i]*x[j]*binary((i,j),q,t)/(q*(1-q)))
        return fsum(terms)
    return mixing


def thermo(g,a,l):
    # Differentiate the re-minimized G. Curvature is for the single projected
    # liquid in coordinates x_Ag, x_Li at fixed T, with x_Sb=1-x_Ag-x_Li.
    g0 = g(a,l)
    h = [(g0-980*(g(a,l,980+d)-g(a,l,980-d))/(2*d))/1000 for d in (.04,.02)]
    require(close(*h,1e-7),h)
    out = dict(C2_kJ_mol=round((4*h[1]-h[0])/3,8))
    for d in (.001,.0005):
        aa = (g(a+d,l)+g(a-d,l)-2*g0)/d**2
        ll = (g(a,l+d)+g(a,l-d)-2*g0)/d**2
        al = (g(a+d,l+d)+g(a-d,l-d)-g(a+d,l-d)-g(a-d,l+d))/(4*d*d)
        out["min_curvature_"+str(d)] = round((aa+ll-hypot(aa-ll,2*al))/2000,4)
    return out


def split(g,a,l):
    # Keep 10% and 90% of the atoms. Both liquids have all three elements.
    # x is continuous at experimental points. For cell grids both parts have integer counts.
    base = g(a,l)
    values = {}
    for i in range(1,79):
        for j in range(1,80-i):
            u,v = i/80,j/80
            b,c = (800*a-i)/720,(800*l-j)/720
            if min(b,c,1-b-c)<1e-10:
                continue
            values[i,j] = round(0.1*g(u,v)+0.9*g(b,c)-base,6)
    return values


def evaluate(s,ledger,phases,archive):
    g = model(s)
    s.read(AG+"followup/README.md")
    s.read(AG+"followup/calculate.py")
    exp = keyed(s.rows(AG+"input/measurements.csv"),4)
    out = keyed(s.rows(AG+"followup/results/calc.csv")+s.rows(AG+"followup/results/supplement.csv"),4)
    require(set(exp)==set(out)=={"860","861","862","LS-03"},"C55 keys")
    grid = {(i,j):dict(N_Ag_80=i,N_Li_80=j,N_Sb_80=80-i-j)
            for i in range(1,79) for j in range(1,80-i)}
    records = []
    for k,r in exp.items():
        old = counts(r["counts"])
        p,b,raw = phases[k],ledger[k],out[k]
        x = [float(r["x"+e]) for e in ELEMENTS]
        wanted = counts(p["counts"])
        n = round(x[0]*800)
        require(x[0]==x[2] and close(sum(x),1) and x[1]<=.17 and
                wanted=={"Ag":n,"Li":800-2*n,"Sb":n} and
                p["T_K"]==b["T_K"]==r["T"]=="980" and close(raw["T"],980) and
                b["analysis"]==p["source"]=="C55" and b["system"]==p["system"]=="Ag-Li-Sb" and
                close(raw["H_exp"],p["H_exp"]) and close(r["H_exp"],b["H_kJ_mol"]) and
                raw["status"]=="published_binary_Muggianu" and old==counts(p["archive_counts"]) and
                (bool(old)==(k!="LS-03")) and (old==wanted)==(k=="861"),k)
        for m,e in enumerate(ELEMENTS,1):
            require(b["el"+str(m)]==e and int(b["n"+str(m)])==wanted[e] and
                    close(b["x"+str(m)],x[m-1]),k)
        if old:
            require(archive[k]["form"]==r["form_A"] and archive[k]["T_K"]=="980" and
                    close(archive[k]["C2_nominal"],raw["C2_nominal"]) and
                    archive[k]["origin"]=="AgLiSb_projected_Wang2014" and sum(old.values())==800,k)
        comment = {
            "860":"Архив 34 Li, проект 36. Отложить до проверки жидкости и опор.",
            "861":"Числа атомов совпадают. Сначала проверить архив и опоры при 980 К.",
            "862":"Архив 128 Li, проект 130. Проекция допускает снижение G при расслоении. Отложить.",
            "LS-03":"Дополнение к серии C55. Вне 427 и очереди."
        }[k]
        p["flag"]=b["phase"]="AgLiSb_projected_Wang2014"
        p["phase"]=b["phase_at_T"]="check_liquid_split" if k=="862" else "unverified"
        b["note"]=comment
        for label,comp in (("exp",{}),("archive",old),("project",wanted)):
            if label=="archive" and not comp:
                continue
            a,l,sb = [comp[e]/800 for e in ELEMENTS] if comp else x
            calc = thermo(g,a,l)
            h = calc["C2_kJ_mol"]
            if label!="project" or k=="861":
                require(close(h,raw["C2_exp" if label=="exp" else "C2_cell"]),k)
            scans = split(g,a,l)
            col = k+"_"+label
            for key in grid:
                grid[key][col] = scans.get(key,"")
            dg,(i,j) = min((v,index) for index,v in scans.items())
            b2,c2 = (800*a-i)/720,(800*l-j)/720
            require((dg<0)==(k=="862") and min(calc["min_curvature_"+str(d)] for d in (.001,.0005))>0,k)
            if k=="862":
                # Independent control using the chapter's stationary-point implementation
                # (d4c43f2, followup/calculate.py, ternary plus ideal atomic term).
                benchmark = {"exp":-14.35967362,"archive":-11.01598317,"project":-13.90094685}
                require(close(dg,benchmark[label],1.e-5),k)
            records.append(dict(id=k,source="C55",T_K=980,grid=label,xAg=a,xLi=l,xSb=sb,
                                H_exp_kJ_mol=r["H_exp"],**calc,
                                C2_minus_C2_exp=round(h-float(raw["C2_exp"]),7),
                                tests=len(scans),lower_G=sum(v<0 for v in scans.values()),
                                min_delta_G_J_mol=dg,N_Ag_80=i,N_Li_80=j,N_Sb_80=80-i-j,
                                xAg_rest=round(b2,10),xLi_rest=round(c2,10),xSb_rest=round(1-b2-c2,10),
                                G_J_mol=round(g(a,l),6),G_10pct=round(g(i/80,j/80),6),
                                G_90pct=round(g(b2,c2),6),action=b["action"],approved="no"))
    require(len(records)==11 and len(grid)==3081,"Ag-Li-Sb")
    s.save("AgLiSb_980.csv",records)
    s.save("split_tests_J_mol.csv",list(grid.values()))
    return dict(points=4,grids=len(records),tests=sum(p["tests"] for p in records),
                lower_G_ids=sorted({p["id"] for p in records if p["lower_G"]}))
