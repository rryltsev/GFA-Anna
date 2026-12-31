"""Verify three follow-up GUI readings and their correspondence to the archive."""
from compare import read
from formula import calc

def main():
    if not __debug__:raise ValueError("Enable assertions")
    screen={r["id"]:r for r in read("screen157.csv") if r["matches"]}
    extra={r["id"]:r for r in read("extra_direct.csv")}
    detail={r["id"]:r for r in read("extra_controls.csv")}
    assert set(screen)==set(extra)==set(detail)=={"281","359","370"}
    for i,d in extra.items():
        s=screen[i]
        v=detail[i]
        assert s["pair"]==d["pair"]==v["pair"] and s["matches"]==d["field"]
        assert all(float(s[k])==float(d[k]) for k in ["M","tol","xB"])
        assert d["xB"]==v["xB"] and d["db"]==v["db"]=="Mied89"
        assert v[d["field"]]==d["display"]
        diff=float(d["display"])-float(s["M"])
        assert abs(diff)<=float(s["tol"])+1.e-10
        for k,f in [("M","Chem"),("A","Alonso")]:
            if v[f]:
                assert abs(float(v[f])+float(v["topo_"+k])-float(v["total_"+k]))<1.01e-6
        if i=="359":
            # The calculator gives a_Cd=.04, the screening input has .10.
            p=calc((4.05,1.91,13,1.4,.04),(4.10,1.52,18.28,2.1,.04),
                   .5,10.7,100.58,0,scale=False)
            assert abs(p["Orig"]-float(d["display"]))<5.01e-7
        else:
            assert abs(float(s[d["field"]])-float(d["display"]))<5.01e-7
        print(i,d["pair"],d["field"],d["display"],"minus archive",round(diff,6))

if __name__=="__main__":main()
