"""Selected evidence. Original visual readings, with targeted numerical tables."""
from round9.w08.cross.index import *
from round8.strict import parse
import pymupdf as fitz
tab1=[
('Pt75Si19B6',990,1134,463),('Pt73Si18B9',992,1105,460),
('Pt72Si15B13',977,1096,486),('Pt73Si12B15',975,1011,470),
('Pt71Si10B19',977,1075,440),('Pt70Si8B22',976,1063,435),
('Pt71Si5B24',975,1084,375)]
tab2=[
('Pt55.95Si6.9B18Cu16.65Ge2.5','9a','1-2'),
('Pt59.99Si6.4B24Cu6.61Ge3','9b','<1'),
('Pt52.5Si10.5B19.5Cu17.5','5','2-5'),
('Pt56.69Si6.4B24Cu9.91Ge3','9b','<1'),
('Pt49.95Si9.4B24Cu16.65','5','<1'),
('Pt48.75Si9B26Cu16.25','5','<1'),
('Pt51.08Si9.9B22Cu17.02','5','1-2'),
('Pt49.95Si8.4B24Cu16.65Ge1','8','2-5'),
('Pt53.38Si6.4B24Cu13.22Ge3','9b','2-5'),
('Pt49.95Si7.4B24Cu16.65Ge2','8','2-5'),
('Pt51.95Si6.9B22Cu16.65Ge2.5','9a','2-5'),
('Pt49.95Si6.4B24Cu16.65Ge3','8','5.3')]
data=[
 ('T7517','10.5075/EPFL-THESIS-7517',209,[
 (77,'method','Ch. 3, p. 59. Copper cone, 20°, hardness profile. Separate suction-cast specimens of 1 and 2 mm.'),
 (78,'figure','Fig. 3:2, a–g. Seven Pt–Si–B starting alloys.'),
 (79,'figure','Fig. 3:3. Pt73Si12B15, eutectic region near 973 K.'),
 (85,'paragraph','§3.5. Glassy 2 mm specimen by XRD for Pt49.95B24Si6.4Ge3Cu16.65.'),
 (86,'figure','Fig. 3:10. Hardness change across the cone, threshold 600 HV.'),
 (86,'paragraph','§4.1. No fully amorphous ternary starting alloy.'),
 (90,'paragraph','Conclusion. The 5.3 mm result concerns the quinary composition and the cone test.'),
 (92,'table','Table 3:1, p. 74. First seven compositions in at.%. Fig. 2, c, qt, Tg and Tx N/A. Selected columns.'),
 (93,'footnote','Table 3:1. qt = quartz tube, ms = melt spun, sc = suction cast. The last two rows specify 2 and 5 mm sc samples of a quinary alloy.'),
 (93,'table','Table 3:2, p. 75. All 12 rows, selected columns. d_c entries retain the original inequalities and ranges.')]),
 ('Houghton','10.1595/205651321X16045078967011',13,[
 (3,'table','Table II. Hallmark specifications by weight.'),
 (8,'paragraph','§3.2. Pt950 and Pd950 alloys, fineness.'),
 (9,'paragraph','§3.3. Pt–Si–B line with Cu and Ge, ref. 11. Ag as an addition in a multicomponent setting.'),
 (10,'reference','Ref. 11. H. Kazemi et al., J. Alloys Compd. 695, 3419.')]),
 ('r4','10.1016/j.actamat.2023.119574',7,[(2,'method','§2.1. Suction casting, water-cooled Cu. Pd31Ni42S27 and Pd40Ni40P20.')]),
 ('r5','10.1088/1742-6596/144/1/012050',6,[(3,'method','Printed p. 2. Pd46Cu35.5P18.5 and Pt60Ni15P25, 8 mm diameter, 10 mm length, B2O3 and water quenching. Sample size.')])]
def put(name,s):
    p=D/name
    if '--record'in sys.argv and not p.exists():p.write_bytes(s.encode('utf8'))
    assert p.read_bytes()==s.encode('utf8'),p
def main():
    nums=Counter()
    for v in tab1+tab2:
        f=parse(v[0]);nums[len(f)]+=1
        assert abs(sum(f.values())-100)<1.e-8,v
    assert nums=={3:7,4:4,5:8}
    write('ternary','composition_at fig state proc Tg Tx Ts_K Tl_K HV',[[v[0],2,'c','qt','N/A','N/A',*v[1:]]for v in tab1])
    write('diameters','composition_at fig dc_mm elements',[[*v,len(parse(v[0]))]for v in tab2])
    recs=[];sources=[];text=['# Casting evidence in selected pages','','Targeted English notes and data transcription. Omitted columns and other pages were outside this extraction. No inferred nominal diameter.','']
    for key,doi,n,items in data:
        f=key+'.pdf';order=Counter()
        with fitz.open(D/f)as doc:assert len(doc)==n
        sources.append(dict(file=f,doi=doi,sha256=digest(D/f),pages=n,read_pages=sorted(set(a[0]for a in items))))
        text+=['## ['+key+']('+f+')','',doi,'']
        for page,kind,s in items:
            order[page]+=1
            name=f'{key}_p{page}_b{order[page]}'
            asset=f'{key}_{page}.jpg'
            assert 1<=page<=n and (D/asset).stat().st_size>1500
            if key=='T7517' and kind=='table':
                tab=table('ternary'if page==92 else'diameters')
                s+='\n\n'+'\n'.join(['| '+' | '.join(line)+' |'for line in [list(tab[0]),['---']*len(tab[0])]+[list(v.values())for v in tab]])
            recs.append(dict(id=name,source=f,page=page,order=order[page],type=kind,content=s,asset=asset))
            text+=['['+name+']('+asset+')','',s,'']
    put('document.md','\n'.join(text))
    put('blocks.jsonl',''.join(json.dumps(v,ensure_ascii=False)+'\n'for v in recs))
    put('extraction.json',json.dumps(dict(method='builtin_vlm',reason='Local processing only, no remote parser. PDF pages rendered by PyMuPDF.',quality='Selected evidence only, numbers checked on source pages. No missing page in requested scope. The two EPFL tables are separate. Other text is condensed.',files=sources,markdown='document.md',blocks='blocks.jsonl',schema=list(recs[0]),count=len(recs)),indent=1))
    z=[json.loads(x)for x in(D/'blocks.jsonl').read_text('utf8').splitlines()]
    assert len(set(x['id']for x in z))==len(z)==16 and len(set(x['asset']for x in z))==14
    assert z==recs
    print('Visual sources',len(sources),'pages',14,'table rows',nums)
if __name__=='__main__':main()
