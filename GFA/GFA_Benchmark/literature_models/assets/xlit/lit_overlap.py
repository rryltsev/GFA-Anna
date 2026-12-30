"""Read-only overlap audit for composition datasets, row numbers exclude headers."""
from pathlib import Path
from fractions import Fraction
import argparse, csv
from openpyxl import load_workbook
from verify import parse,norm,xlit

HERE = Path(__file__).resolve().parent

def datasets():
    yield "X21", [(r[0],r[3]) for r in xlit.data_table("x21_mmc1.docx")[1:]]
    for tag,filename,a,b in [("DU22","du_unfeaturised.csv","formula","target"),
                             ("D20","D20_data.csv","composition","Dmax")]:
        with (HERE/filename).open(encoding="utf8") as f:
            yield tag,[(r[a],r[b]) for r in csv.DictReader(f)]
    wb=load_workbook(HERE/"Supplementary Materials"/"Appendix A.xlsx",read_only=True,data_only=True)
    yield "Z23",[(r[1],r[2]) for r in list(wb.active.values)[2:]]
    wb.close()

def main(out):
    with Path("round9/Dmax.csv").open(encoding="utf-8-sig") as f:
        r9=list(csv.reader(f,delimiter=";"))[1:]
    systems={r[1]:r[1].split("-") for r in r9}
    with (out/"literature_overlap.csv").open("w",newline="",encoding="utf8") as fp:
        w=csv.writer(fp)
        w.writerow(["model_id","record","formula","published_mm","system","case","obs_id","R9_mm"])
        for tag,data in datasets():
            unknown=exact=sup=provided=0
            for i,(formula,target) in enumerate(data,1):
                try:
                    p=norm(parse(formula))
                except (AssertionError,IndexError,TypeError,ValueError):
                    unknown+=1
                    w.writerow([tag,i,formula,target,"","unresolved","",""])
                    continue
                for system,e in systems.items():
                    if not set(e).issubset(p):
                        continue
                    sup+=1
                    match=[r for r in r9 if system==r[1] and len(p)==3 and
                           all(abs(p[a]-float(Fraction(x)))<1.e-10 for a,x in zip(e,r[4:7]))]
                    if match:
                        exact+=len(match)
                        provided+=len(match)*int(target not in (None,""))
                        for row in match:
                            w.writerow([tag,i,formula,target,system,"exact",row[0],row[7].replace(",",".")])
                    else:
                        w.writerow([tag,i,formula,target,system,"contains","",""])
            print(tag,len(data),"unresolved",unknown,"contains incl exact",sup,"exact",exact,"with D",provided)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",type=Path,required=True)
    main(ap.parse_args().out)
