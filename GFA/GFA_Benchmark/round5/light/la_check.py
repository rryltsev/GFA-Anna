"""Check local visual transcription against Table 1 and Figs. 1, 2a of Zhao et al. (2017).
The marker geometry comes directly from the vector PDF in points.
"""
import csv,hashlib,itertools,json,re
from pathlib import Path as P
import pymupdf as fitz
source=P("LaCuGa.pdf")
assert hashlib.sha256(source.read_bytes()).hexdigest()==json.loads(P(str(source)+".meta.json").read_text())["sha256"]
d=fitz.open(source)
records=list(csv.DictReader(P("La_reader2.csv").read_text(encoding="utf-8-sig").splitlines()))
assert len(records)==9
ref={r["formula"]:r["Dmm"] for r in records}
# Fig.1 vertices in point units correspond to La65Ga5Cu30 and La85Ga5Cu10 on the baseline, and La65Ga25Cu10 at the apex.
points={}
for item in d[1].get_drawings():
 r=item["rect"]
 if r.x0<350 or r.y0<570 or not (5.9<r.width<6.1 and 5.9<r.height<6.1 and item['fill']):continue
 x,y=(r.x0+r.x1)/2,(r.y0+r.y1)/2
 ga=5+20*(710.809-y)/(710.809-585.451)
 la=65+20*(x-367.627)/(512.501-367.627)-0.5*(ga-5)
 cu=100-la-ga
 assert max(abs(t-round(t)) for t in [la,ga,cu])<.03
 f=f"La{round(la)}Ga{round(ga)}Cu{round(cu)}"
 # Blue markers overprint dark markers at exactly the same coordinate.
 if f in points: assert item["fill"][2]>.6 and points[f]["x"]==round(x,4) and points[f]["y"]==round(y,4)
 points[f]=dict(x=round(x,4),y=round(y,4),La=round(la,4),Ga=round(ga,4),Cu=round(cu,4),blue=item["fill"][2]>.6)
assert set(ref)==set(points)
assert {f for f,r in points.items() if r["blue"]}=={f for f,v in ref.items() if v=='3'}
xrd=re.findall(r'(La\d+Ga\d+Cu\d+)\s+([23])\s+mm',d[2].get_text().split('Fig. 2.')[0])
assert xrd==list(ref.items())
table=d[1].get_text().splitlines()
for r in records:
 i=table.index(r["formula"])
 assert [table[i+offset] for offset in (1,2,3,5,6)]==[r[k] for k in ["Dmm","Tg","Tx","Tm","Tl"]]
 assert int(table[i+4])==int(r['Tx'])-int(r['Tg'])
print(json.dumps(dict(points=points,fig2=xrd,table_checks=len(records),different=sum(x!=y for x,y in itertools.combinations(ref.values(),2))),indent=1))
