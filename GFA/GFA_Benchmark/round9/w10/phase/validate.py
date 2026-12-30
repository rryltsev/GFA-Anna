"""Read frozen coordinates. Check evidence files, formula-unit accounting, scope and status. Offline."""
from support import *
from collections import defaultdict
from functools import lru_cache
from PIL import Image
import pymupdf as fitz

sha=lru_cache(None)(digest)
frozen={
'Ni-P-Ta.csv':'8fb7e02e1b9ab0984f2baaaaf80b2c854bda068e505399a00844f059867da94f',
'Ni-P-Ta_options.csv':'c8167c282afc875fa8834053d79ee9d2f03b3f9de7ef32a0bdd4c1a1eab43dd6',
'Nb-Ni-Sb.csv':'e69bb9264b14bfb454a45f5c534587046840dbbc08951d2fc5e4fbf2359b1fa8',
'Nb-Ni-Sb_options.csv':'94fe97661c7c3a05e5884676a71cee4c20f7d41125187be3ceb67daf4fc06cb4',
'ta_edge.csv':'46bdb644f983b1c1d9d1e5bb7ced7be6d2993fcd7a704aa6d4e26733b1ca6358',
'sb_table1.csv':'ff35ed29e9708bb2f42e109d954abd2e8eecb5b7eeb6e2f1a24513d12f1b1db5'}
for n,v in frozen.items():
    assert sha(n)==v,n

requests=[json.loads(row) for row in (d/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()]
got={r['path']:r for r in requests if 'sha256' in r}
valid={}
for n,r in got.items():
    assert sha(n)==r['sha256'] and (d/n).stat().st_size==r['size'],n
    if not r['size']:
        assert n=='P2Thesis.pdf'
        continue
    if n.endswith('.json'):data(n)
    if n.endswith('.jpg'):
        with Image.open(d/n) as im: im.verify()
    if n.endswith('.pdf'):
        with fitz.open(d/n) as doc:assert len(doc)>0
    valid[n]=r
assert sha('Muramatsu75.pdf')==sha('MuramatsuJP75.pdf')
assert data('SbOAI.json')['open_access']['oa_status']=='closed'
with (d/'search.tsv').open(encoding='utf-8-sig',newline='') as f:
    searches=list(csv.DictReader(f,delimiter='\t'))
assert all(int(z['id'])==k+1 and z['terms'] for k,z in enumerate(searches))
sources=[
 ('Ni-P-Ta','TaP_21_c.json','TaP_21','Crossref metadata only. Text ranges on publisher website, Isothermal section paragraph 1','metadata'),
 ('Ni-P-Ta','TaP_21_o.json','TaP_21','Abstract, formulas and PXRD, 0-67 at.% P','abstract'),
 ('Ni-P-Ta','TaP_large1.jpg','TaP_21','Fig.1, 2167x1176, clipped apex. Gray at base gives approx binary projections','published_figure'),
 ('Ni-P-Ta','TaP_large3.jpg','TaP_21','Fig.3, labels on top, formula endpoint x=1.18, not 0.18','published_figure'),
 ('Ni-P-Ta','eis20.pdf','','PDF 42, printed 40, column text and Fig.1. Refined compounds. T transferred only from 2021','conference'),
 ('Ni-P-Ta','TaPV17.pdf','','Visnyk Lviv 2015. PDF 2, printed 33 para. 2. Only Ta-P binary','binary'),
 ('Ni-P-Ta','TaPV18.pdf','','Kushnir & Lomnytska 2018 pp.31-32 Tables 1-2, TaP at 1070 K versus TaP2 at 870 K','binary'),
 ('Ni-P-Ta','Mn19_o.json','Mn19','Abstract, TaP2 breakdown onset 970(2) K. Different ternary','binary_abstract'),
 ('Ni-P-Ta','Mn19_5.jpg','Mn19','Fig.5, peak marked 1180 K. Not a direct reading of onset at 970(2) K','context'),
 ('Ni-P-Ta','NiP09_1.jpg','NiP09','Fig.1, general Ni-P diagram with uncertain P-rich region','binary'),
 ('Ni-P-Ta','NiP09_2.jpg','NiP09','Fig.2, x(P) in percent, T in C, Ni2P at 796.85 C','binary'),
 ('Ni-P-Ta','NiP09_4.jpg','NiP09','Fig.4, Ni5P4 + NiP2 at 796.85 C','binary'),
 ('Ni-P-Ta','NiP09_o.json','NiP09','Abstract, limitations of high-P data','context'),
 ('Ni-P-Ta','Berger80_c.json','Berger80','Early report, only metadata available. No new points','exclude'),
 ('Ni-P-Ta','cod_P-Ta-Ni.csv','','COD exact three elements, no eligible records','catalogue'),
 ('Ni-P-Ta','cod_Ta-Ni.csv','','COD exact binary, nominal points and metastable alloys are not solvus data','catalogue'),
 ('Ni-P-Ta & Nb-Ni-Sb','TaMu04_1L.jpg','TaMu04','Fig.1, Ta-Ni and Nb-Ni compiled ranges, horizontal axis is A = Ta or Nb. No common T','context'),
 ('Nb-Ni-Sb','NbSb_05_c.json','NbSb_05','Crossref bibliography, Table 1 reference only. Values from public index, source PDF needed','metadata'),
 ('Nb-Ni-Sb','SbOAI.json','NbSb_05','OpenAlex OA status','metadata'),
 ('Nb-Ni-Sb','NbSb_05_o.json','NbSb_05','Abstract: X narrow, no evidence for ternary extension of binary compounds','abstract'),
 ('Nb-Ni-Sb','sb_table1.csv','NbSb_05','Local transcription of Table 1 p.1167, cross-check pp.1166,1168-69, hash of transcription only','index_transcription'),
 ('Nb-Ni-Sb','X01_o.json','X01','Formula and cell from Wang and Mar, 2001, abstract','abstract'),
 ('Nb-Ni-Sb','cod_Sb-Ni-Nb.csv','','COD exact ternary. One crystal structure 1526921','catalogue'),
 ('Nb-Ni-Sb','1526921.cif','X01','Pnnm, site occupancies and symmetry operators. Same structure, no new phase or T','structure'),
 ('Nb-Ni-Sb','NiSb08_3.jpg','NiSb08','Fig.3, NiSb2 limit, Sb-rich corner liquid','calculation'),
 ('Nb-Ni-Sb','NiSb08_4.jpg','NiSb08','Fig.4, beta Ni3Sb instead of Ni5Sb2 near 1070 K','calculation'),
 ('Nb-Ni-Sb','NbSb26PMC.pdf','NbSb26','p.3 section 4.1 EPMA-WDX and DTA, Fig.6 model, ref.10 on p.6','binary'),
 ('Nb-Ni-Sb','NbSb26PMC_ESI.pdf','NbSb26','ESI p.2 Table S2 only E1. Si labels in P2 and P3 inconsistent','binary'),
 ('Nb-Ni-Sb & Ag-Nb-Ni','Muramatsu75.pdf','Muramatsu75','pp.64-66 Figs.3-5 Table 2 Ni mass fractions, plus p.69 orthorhombic beta. Mu starts at 900 C','binary'),
 ('Nb-Ni-Sb & Ag-Nb-Ni','NbNi-UQ.pdf','NbNi23','pp.23-24 literature summary incl. 1074 K. Check [26] against primary. pp.30-31 D0a delta','context'),
 ('Ag-Nb-Ni','Ag11_o.json','Ag11','Abstract. Liquid demixing and melt spinning','exclude'),
 ('Ag-Nb-Ni','A13s.json','10.7566/jpsj.82.124603','Glass-forming compositions from Monte Carlo','exclude'),
 ('Ag-Nb-Ni','Ag17_c.json','Ag17','Binary Ag-Ni Table II p.2284 via public author index, only metadata locally','metadata'),
 ('Ag-Nb-Ni','AgNb_c.json','AgNb','Binary Ag-Nb compilation, no 1070 K coordinates','metadata'),
 ('Ag-Nb-Ni','AgCuNb_c.json','AgCuNb','Ag-Cu-Nb is different chemistry','exclude'),
 ('Ag-Nb-Ni','cod_Ni-Ag-Nb.csv','','COD exact ternary, no eligible records','catalogue')]
doi=lambda code:code if not code or code.startswith('10.') else data(code+'_c.json')['message']['DOI']
registry=[]
for system,n,ref,locator,role in sources:
    if n=='sb_table1.csv':
        address=read(n)[0]['public_index']
    else:
        address=valid[n]['url']
    registry.append((system,n,role,doi(ref),locator,address,sha(n)))
save('locators.csv','system source role DOI locator URL sha256',registry)
save('sources.csv','source valid_nonempty size_bytes URL sha256',[(n,n in valid,z['size'],z['url'],sha(n)) for n,z in sorted(got.items())])
for c,nx in [('cod_Sb-Ni-Nb.csv',1),('cod_Ni-Ag-Nb.csv',0),('cod_P-Ta-Ni.csv',0)]:
    rows=list(csv.DictReader(x for x in (d/c).read_text(encoding='utf8').splitlines() if x and not x.startswith('#')))
    assert len(rows)==nx
    if rows:assert rows[0]['file']=='1526921'

checks=[]
retired={(z['filename'],z['phase'],z['index']) for z in read('retired.csv')}
assert retired=={('Nb-Ni-Sb_options.csv','mu_Nb_rich','0')}
for n,nrow,ngroup in [('Ni-P-Ta.csv',34,22),('Ni-P-Ta_options.csv',5,3),('Nb-Ni-Sb.csv',19,15),
                        ('Nb-Ni-Sb_options.csv',6,4),('X_option.csv',1,1),('binary_options.csv',10,7)]:
    tab=read(n)
    by=defaultdict(list)
    unique=set()
    out=0
    for r in tab:
        s=r['system']
        v=tuple(float(r['x'+e]) for e in s.split('-'))
        assert abs(sum(v)-1)<2e-11 and min(v)>=0
        assert np.max(abs(np.array(v)-fractions(r['formula'],s)))<1.1e-11
        assert sha(r['source'])==r['sha256']
        assert (r['T_K'],v) not in unique
        unique.add((r['T_K'],v))
        by[(r['T_K'],r['phase'])].append(r)
        if (n,r['phase'],r['index']) in retired:out+=1
        if n in ('Ni-P-Ta.csv','Nb-Ni-Sb.csv'):
            assert r['T_K']=='1070'
            assert v[1 if 'Ta' in s else 2]<=.67
    assert len(by)==ngroup and len(tab)==nrow
    for k,items in by.items():
        assert [int(r['index']) for r in items]==list(range(len(items))) and len(items)<=2
    checks.append((n,len(tab),len(by),out,sha(n)))
for n in ['AgNi_only.csv','NiP_only.csv']:
    for r in read(n):
        assert abs(sum(float(r['x'+e]) for e in r['system'].split('-'))-1)<1e-12
        assert sha(r.get('source') or r['metadata'])==(r.get('sha256') or r['metadata_sha256'])
assert sum(x[3] for x in checks)==1
assert sum(z['kind']=='sample_point' for z in read('Nb-Ni-Sb.csv'))==5
assert len(read('Mur_table2.csv'))==48 and len(read('X_sites.csv'))==18
save('shape_checks.csv','source rows groups retired_rows sha256',checks)
save('manifest.csv','file sha256',[(p.name,sha(p)) for p in sorted(d.iterdir()) if p.is_file() and p.name!='manifest.csv'])
print('OK:',len(valid),'nonempty transfer files,',len(registry),'locators,',len(searches),'search batches.')
print('Frozen six files match. Retire mu_Nb_rich. No full one-temperature triangular isotherm.')
