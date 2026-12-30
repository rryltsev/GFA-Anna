"""Render review images and index targeted English evidence without transmitting the paper."""
from pathlib import Path
import sys,json,hashlib,csv
D=Path(__file__).resolve().parent; B=D.parents[1]
sys.path.insert(0,str(B/'local_lib'))
import pymupdf as fitz
name="10.1016@j.intermet.2009.04.012.pdf"
sha="91971ca24c5258ff21721b1a3384f2dd1ac71907baefc76e4dc3674983021f50"
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
S=next(p for p in (Path.home()/'Downloads'/name,D.parent/'sources'/name)if p.is_file()and digest(p)==sha)
doc=fitz.open(S)
assert len(doc)==4
def render(i,scale,clip,name):
    doc[i-1].get_pixmap(matrix=fitz.Matrix(scale,scale),clip=fitz.Rect(*clip)if clip else None).save(D/(name+'.png'))
for i in range(1,5):render(i,1.9,None,f'p{i}')
for args in [(2,4.2,(33,62,292,265),'phase'),(2,3,(37,524,567,745),'table1'),(3,3,(294,638,560,751),'table2'),
             (3,2.8,(30,58,288,223),'fig2'),(3,2.8,(29,507,290,716),'fig3'),(3,2.8,(308,57,564,243),'fig4')]:
    render(*args)
for i,box in enumerate([(188,200,260,245),(135,222,181,247),(150,112,191,138)]):
    render(2,8,box,f'phase{i}')
blocks=[]
def add(page,type_,content,asset=None,**kw):
    n=1+sum(r['page']==page for r in blocks)
    r=dict(id=f'p{page:03}-b{n:03}',page=page,print_page=967+page,order=n,type=type_,content=content,**kw)
    if asset:r['asset']=asset
    blocks.append(r)
def fig(n,page,asset,cap,measurements=None):
    order=1+sum(r['page']==page for r in blocks)
    m=dict(measurements=measurements)if measurements else {}
    add(page,'figure','',asset,caption_id=f'p{page:03}-b{order+1:03}',**m)
    add(page,'caption',f'Fig. {n}. '+cap)
def rows(n):
    with (D/f'table{n}.csv').open(encoding='utf8')as f:return list(csv.DictReader(f))
add(1,'title','Effect of mischmetal substitution on the glass-forming ability of Mg–Ni–La bulk metallic glasses')
add(1,'protocol','Ni–La and Ni–LaMM master alloys were arc melted in Ti-gettered argon. Stoichiometric Mg was added before induction melting and casting under high-purity argon. Ribbons were made by melt spinning in He at an injection pressure of 0.4 bar (40 kPa) through a 0.8 mm nozzle.')
add(1,'mixture','LaMM composition, mass %',composition_mass_percent=dict(La=54.54,Nd=34.94,Pr=5.85,Ce=3.67,Fe=0.685,Mg=0.274,S=0.027,P=0.014))
fig(1,2,'phase.png','Liquidus projection of the Mg–Ni–La ternary diagram [9]. The two ternary eutectics are indicated as E1 and E2. The compositions pinpointed near E2 are observed as numbered. The axes show at.% of Mg, La and Ni.','fig1.csv')
add(2,'protocol','Ribbon nozzle-to-wheel distance about 5 mm. Injection casting of rods in water-cooled copper dies with 0.5 to 6 mm cylindrical cavities. Dc is the maximum diameter of a fully glassy rod. Below 0.5 mm, Dc was derived from maximum amorphous ribbon thickness xc. A typical Dc/xc is of order 4. XRD with Cu Kα radiation, DSC at 20 K/min. Tm denotes the solidus and Tl the liquidus.',continues_from='p001-b002')
add(2,'phase','E2: Mg69Ni18La13, 763 K. E1: Mg87Ni11.5La1.5, 768 K. These are reported eutectics, not additional Dc measurements.')
add(2,'table','Table 1. Critical amorphous diameter (Dc), thermal measured parameters (Tg, Tx, Tm and Tl) and the calculated GFA parameters ΔTx, Trg and γ for the Mg–Ni–La and Mg–Ni–LaMM systems.','table1.png',records=rows(1),table_file='table1.csv',notes='Merged codes propagated to both rows. Recalculated ratios and method tags are separate from printed values.')
fig(2,3,'fig2.png','Critical amorphous diameter (Dc) as a function of the Ni + La/LaMM content (at.%) for the alloy compositions along the Mg – Mg50Ni30La20 line (Ni:La ~ 1.5).','fig2.csv')
add(3,'result','Alloy 7 is explicitly reported below 0.2 mm. The square and triangle for alloy 9 correspond to the same 1 mm diameter.')
fig(3,3,'fig3.png','DSC curves for the eutectic Mg69Ni18La13 alloy and for the alloys with maximum Dc Mg60Ni23.6La16.4 and Mg65Ni20LaMM15 obtained at a continuous heating rate of 20 K/min.')
fig(4,3,'fig4.png','XRD patterns for the alloys with the largest critical amorphous diameter.')
add(3,'table','Table 2. Critical amorphous diameters for alloys containing 15 at.% RE with the same proportion of RE elements as in the LaMM.','table2.png',records=rows(2),table_file='table2.csv')
add(4,'conclusion','The authors report 2.5 mm for Mg60Ni23.6La16.4 and 2 mm for Mg65Ni20LaMM15.')
add(4,'reference','[9] Effenberg G, Aldinger F, Rogl P, editors. Ternary alloys. A comprehensive compendium of evaluated constitutional data and phase diagrams, vol. 18. 2001. p.136.')
(D/'blocks.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n'for r in blocks),encoding='utf8')
verified=[json.loads(x)for x in (D/'blocks.jsonl').read_text(encoding='utf8').splitlines()]
ids={b['id']for b in verified}
assert len(ids)==len(blocks)and {b['page']for b in verified}==set(range(1,5))
for b in verified:
    for k in ['asset','measurements','table_file']:
        if k in b:assert (D/b[k]).is_file()
    for k in ['continues_from','caption_id']:
        if k in b:assert b[k]in ids
inputs=[B/'round6/observations.csv',B/'round5/phases/phases.csv']
manifest=dict(filename=name,sha256=sha,doi='10.1016/j.intermet.2009.04.012',method='builtin_vlm',
    reason='Local visual inspection was required. No external upload or OCR.',pages=4,requested=[1,2,3,4],reviewed=[1,2,3,4],printed=[968,969,970,971],
    scope='Targeted extraction of both tables, all figure captions and protocol data. English summaries of the relevant surrounding text. Not a full transcription.',
    blocks='blocks.jsonl',schema='id, page (one-based), print_page, order, type, content. Optional asset and records, file links and block references.',
    checks='Both tables matched the printed pages and every cell token in the text layer. Fig. 2 compared to all six matching row pairs in Table 1. The 5 inherited La compositions and diameters match.',
    limitations='The lower endpoint for alloy 6 is unspecified. Three sub-0.5 mm La results are ribbon-derived. Figure 1 covers the Mg-rich sector only. No additional points inferred from graph coordinates.',
    input_sha256={str(p.relative_to(B).as_posix()):digest(p)for p in inputs},
    files={p.name:digest(p)for p in sorted(D.iterdir())if p.is_file()and p.name!='manifest.json'})
(D/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print(len(verified),'reviewed blocks',len(manifest['files']),'hashed files')

