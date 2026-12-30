"""Independent, local reconciliation of three user-provided papers with the locked observations.
Run with the workspace interpreter and PYTHONPATH=local_lib. No network or fitting.
"""
import csv, json, hashlib, re
from pathlib import Path
from itertools import combinations
import pymupdf as pdf

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
info={
    'Mo':('lai2019','10.1016/j.jnoncrysol.2019.119657',7,'1830618ca587a5ee1b36ecec6e60146d8ecee6bc85c5ee46a66ff4145f9fbb21'),
    'W':('lai2020','10.1016/j.jnoncrysol.2020.120194',6,'0f003dfe3f2ce45e96c8aa01a5722f7a7b80720d6339ac713480486578d49e47'),
    'Nb':('dun2012','10.1016/j.jnoncrysol.2012.08.007',5,'cd92b476850fa34e7f24bb75c27ca0f49ee4b525e78362d2cad67a22a52e0fbb')}
# Manual centroid coordinates in the 4x crops. Axes in order Co,M,B.
# Map legend differs between the two articles. A half filled disk is always dc < 1 mm.
maps={
'Mo':{
'limits':(64,762,25,628,54,14,40),
'red_star':[(440,442)],
'black_star':[(386,303)],
'blue_disk':[(373,234),(319,280),(386,350),(440,350),(332,396),(386,396),(440,396),(386,442),(494,442),(386,489),(440,489),(494,489),(440,536)],
'half':[(440,303),(332,350),(494,396)]},
'W':{
'limits':(64,766,87,694,52,12,40),
'red_star':[(365,346),(415,390),(515,477),(452,498)],
'green_disk':[(340,303),(428,325),(302,368),(352,412),(402,455),(390,519),(565,519),(440,563),(553,585),(428,628)],
'blue_disk':[(465,433),(503,542),(490,607)],
'half':[(478,368),(528,412),(578,455),(340,477),(615,563),(377,585),(540,650),(478,672)]}}
# Tables independently transcribed from the high-resolution Table 1 page crops.
# Tg, Tx, DeltaTx, Tl, Tm (if given), dc. Preserve printed DeltaTx even on mismatch.
tables={
'Mo':[
('Co63Mo24B13',856,887,31,1567,1528,1),
('Co63Mo20B17',844,885,41,1570,1544,1),
('Co64Mo22B14',834,886,52,1569,1539,2),
('Co59Mo28B13',869,916,57,1548,1328,1.5)],
'W':[
('Co69W17B14',845,890,45,1621,1563,1),
('Co66W19B15',876,924,48,1627,1436,1.5),
('Co62W24B14',886,958,72,1641,1387,1.5),
('Co63W21B16',890,965,75,1636,1594,2),
('Co59W26B15',928,987,59,1637,1409,2),
('Co56W28B16',942,1025,83,1635,1389,2),
('Co54W27B19',975,1030,65,1639,1403,1)],
'Nb':[
('Co64Nb8B28',885,905,20,1365,'',1.5),
('Co63Nb8B29',888,920,32,1380,'',2),
('Co62Nb8B30',895,935,40,1350,'',2),
('Co61Nb8B31',913,950,37,1425,'',1.5),
('Co60Nb8B32',923,958,35,1432,'',1.5)]}
# Bottom trace in W Fig 1b reads Co66W16B15, sums to 97. Do not silently relabel.
xrd={'Mo':{'Co63Mo24B13':1,'Co63Mo20B17':1,'Co59Mo28B13':1.5,'Co64Mo22B14':2},
     'W':{'Co56W28B16':2,'Co59W26B15':2,'Co65W22B13':2,'Co63W21B16':2,'Co62W24B14':1.5,'Co67W16B17':1.5},
     'Nb':{f'Co{65-i}Nb8B{27+i}':q for i,q in enumerate([1.5,2,2,1.5,1.5],1)}}
warn={'Co64Mo22B14':'trace nanocrystals in TEM, Fig 2c-f',
      'Co63W21B16':'inlet crystals, possible according to p.4 narrative, Fig 4 caption differs',
      'Co56W28B16':'inlet crystals, possible according to Fig 4 caption, p.4 narrative differs',
      'Co66W19B15':'bottom trace in Fig 1b has invalid stoichiometry; Fig 1a and Table 1 agree'}
def load(path):
    with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,data):
    with open(HERE/name,'w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(data[0]));w.writeheader();w.writerows(data)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def maps_read(m):
    result={}
    if m=='Nb':return {f:(str(d),'XRD','','','','','','') for f,d in xrd[m].items()}
    left,right,top,bottom,c0,t0,t1=maps[m]['limits']
    for mark,each in maps[m].items():
        if mark=='limits':continue
        label={'red_star':'2','green_disk':'1','black_star':'1.5','blue_disk':'1' if m=='Mo' else '1.5','half':'<1'}[mark]
        for x,y in each:
            t=t1-(t1-t0)*(y-top)/(bottom-top)
            c=c0+(t1-t0)*(x-left)/(right-left)-0.5*(t-t0)
            b=100-c-t
            dev=max(abs(round(v)-v) for v in [b,c,t])
            assert dev<.10,(c,t,b,dev)
            f=f'Co{round(c)}{m}{round(t)}B{round(b)}'
            assert f not in result
            result[f]=(label,mark,x,y,round(c,4),round(t,4),round(b,4),round(dev,4))
    return result

def render():
    documents=[]
    rects={'Mo':[(2,(75,378,281,562),4,'map'),(5,(34,50,559,143),2.5,'table')],
      'W':[(2,(313,57,512,260),4,'map'),(2,(400,310,559,439),4,'xrd'),(2,(419,413,487,429),12,'check'),(4,(32,54,291,165),4,'table')],
      'Nb':[(3,(31,48,557,179),2.5,'table'),(2,(326,559,548,749),4,'xrd')]}
    for m,(n,doi,k,h) in info.items():
        file=Path.home()/'Downloads'/(n+'.pdf')
        assert sha(file)==h
        with pdf.open(file) as d:
            assert len(d)==k and doi in d[0].get_text()
            for j,page in enumerate(d,1):
                s=1.75 if j<=5 else 1.
                if not (HERE/f'{n}_{j}.png').exists():page.get_pixmap(matrix=pdf.Matrix(s,s)).save(HERE/f'{n}_{j}.png')
            for j,r,s,tag in rects[m]:
                if not (HERE/f'{m}_{tag}.png').exists():d[j-1].get_pixmap(matrix=pdf.Matrix(s,s),clip=pdf.Rect(r)).save(HERE/f'{m}_{tag}.png')
        documents.append(dict(source=file.name,doi=doi,sha256=h,pdf_pages=k,requested_pages=list(range(1,k+1)),visually_checked_pages=list(range(1,k+1)),page_images=[f'{n}_{i}.png' for i in range(1,k+1)],crops=[f'{m}_{r[-1]}.png' for r in rects[m]]))
    return documents

def run():
    docs=render()
    original=ROOT/'round6/observations.csv'
    allrows=load(original)
    data=[];thermo=[];audit=[];proof=[]
    for m,(n,doi,k,h) in info.items():
        fig='Fig. 3' if m=='Nb' else 'Fig. 1a'
        journalpage={'W':4,'Mo':5,'Nb':3062}[m]
        region={'W':(15,30,11,19),'Mo':(18,28,11,17),'Nb':(8,8,28,32)}[m]
        decoded=maps_read(m)
        rows=[r for r in allrows if r['system']=='B-Co-'+m]
        assert len(rows)==len(decoded) and set(decoded)=={r['formula'] for r in rows}
        table={f:(j,d) for j,(f,*_,d) in enumerate(tables[m],1)}
        assert set(table)<=set(decoded) and set(xrd[m])<=set(decoded)
        for j,(f,tg,tx,delta,tl,tm,diam) in enumerate(tables[m],1):
            thermo.append(dict(pdf=n+'.pdf',page=journalpage,locator='Table 1',row=j,formula=f,dc_mm=diam,dc_pm_mm=.1 if m=='Nb' else '',Tg_K=tg,Tx_K=tx,Tl_K=tl,Tm_K=tm,T_pm_K=5 if m=='Nb' else '',dTx_printed_K=delta,dTx_computed_K=tx-tg,consistent=delta==tx-tg))
        for f,tg in [('Co60W23B17',850),('Co65W22B13',880)] if m=='W' else []:
            assert f in decoded and f not in table
            z={key:'' for key in thermo[0]}
            z.update(pdf=n+'.pdf',page=6,locator='Table 2',row=2 if tg==850 else 4,formula=f,Tg_K=tg)
            thermo.append(z)
        local=[]
        for r in rows:
            f=r['formula'];d,sym,x,y,c,t,b,err=decoded[f]
            v={el:int(num) for el,num in re.findall(r'([A-Z][a-z]?)([0-9]+)',f)}
            assert sum(v.values())==100
            assert [v['B'],v['Co'],v[m]]==[round(float(r['x'+str(i)])*100,9) for i in range(1,4)]
            assert r['geometry']=='rod' and r['units']=='mm' and r['doi']==doi
            assert r['method']=='Cu_mould_rod_XRD'
            assert not any(r[q] for q in ['Tg','Tx','Tl'])
            if d.startswith('<'):assert d==r['Dmm']
            else:assert float(d)==float(r['Dmm'])
            if f in table:assert float(d)==table[f][1]
            if f in xrd[m]:assert float(d)==xrd[m][f]
            inside=region[0]<=v[m]<=region[1] and region[2]<=v['B']<=region[3]
            local.append(dict(system=r['system'],obs_id=r['obs_id'],formula=f,Dmm_round6=r['Dmm'],Dmm_read=d,matched=True,pdf=n+'.pdf',doi=doi,fig_page=3061 if m=='Nb' else 2,figure=fig,mark=sym,x_px=x,y_px=y,Co_at_raw=c,M_at_raw=t,B_at_raw=b,max_err_at=err,table1_page=journalpage if f in table else '',table1_row=table.get(f,('',''))[0],XRD_label_mm=xrd[m].get(f,''),in_method_range=inside,qualification=warn.get(f,'')))
        data.extend(local)
        audit.append(dict(system=rows[0]['system'],compositions=len(rows),matched=len(local),direct_table=len(table),unambiguous_XRD=len(xrd[m]),outside_method=sum(not q['in_method_range'] for q in local),bounds=sum(q['Dmm_read'].startswith('<') for q in local),max_coordinate_offset_at=max([q['max_err_at'] or 0 for q in local])))
    assert len(thermo)==18 and len(data)==48
    save('observations_checked.csv',data);save('thermal.csv',thermo);save('summary.csv',audit)
    print(audit)
    registry=ROOT/'round5/phases/phases.csv'
    lock=json.loads((ROOT/'round6/phase_inputs.json').read_text(encoding='utf-8'))['sha256']
    assert sha(registry)==lock['round5/phases/phases.csv']
    available=load(registry)
    phases=[]
    for n,loc,formula,printed,code,cond in [('lai2019','pp.2-4 Fig.2c,d','Co64Mo22B14','Co23B6','Co23B6','trace FCC metastable phase, SAED'),('lai2019','pp.2-4 Fig.2e,f','Co64Mo22B14','Co2Mo3','Co2Mo3','trace tetragonal sigma phase, SAED'),('lai2020','pp.4-5 Fig.4','Co63W21B16 or Co56W28B16','CoWB','WCoB','orthorhombic Pnma, upper part of rod, text vs caption')]:
        row=next(r for r in available if r['formula']==code)
        phases.append(dict(pdf=n+'.pdf',location=loc,parent_alloy=formula,reported_phase=printed,registry_name=code,level=row['level'],diagnostic=cond))
    save('phases_checked.csv',phases)
    return docs,original,registry
if __name__=='__main__':
    docs,original,registry=run()
    blocks=[]
    for m,(n,doi,pages,_) in info.items():
        figures={'Mo':[(2,'map','Fig. 1a'),(3,None,'Fig. 2, TEM and SAED of Co64Mo22B14'),(5,'table','Table 1')],
           'W':[(2,'map','Fig. 1a'),(2,'xrd','Fig. 1b'),(3,None,'Fig. 2, TEM and SAED of Co56W28B16'),(4,'table','Table 1'),(5,None,'Fig. 4, position-specific XRD'),(6,None,'Table 2, Tg')],
           'Nb':[(2,'xrd','Fig. 3, printed page 3061'),(3,'table','Table 1, printed page 3062'),(4,None,'Fig. 6, HRTEM of Co61Nb8B31')]}
        for j,tag,content in figures[m]:
            order=1+sum(b['page']==j and b['source']==n for b in blocks)
            blocks.append(dict(source=n,id=f'{n}-p{j}-b{order}',page=j,order=order,type='table' if content.startswith('Table') else 'figure',content=content,asset=f'{m}_{tag}.png' if tag else f'{n}_{j}.png'))
    with open(HERE/'blocks.jsonl','w',encoding='utf-8') as f:
        for b in blocks:f.write(json.dumps(b)+'\n')
    parsed=[json.loads(r) for r in (HERE/'blocks.jsonl').read_text().splitlines()]
    assert len({b['id'] for b in parsed})==len(parsed)
    for b in parsed:
        assert (HERE/b['asset']).is_file() and 1<=b['page']<=next(r['pdf_pages'] for r in docs if r['source']==b['source']+'.pdf')
    out=dict(method='builtin_vlm',reason='Local inspection required, no file transfers',renderer='PyMuPDF',scope='Focused audit of compositions, critical diameters, thermal data, protocols and phases, not full transcription',documents=docs,blocks='blocks.jsonl',block_fields=list(parsed[0]),gaps='No missing pages. See notes.md for author inconsistencies.',checks=['Visual reading of all pages, larger figure and table crops','Independent formula and diameter check against round6','Registry identity and phase names'],inputs={str(x.relative_to(ROOT)):sha(x) for x in [original,registry]},files={x.name:sha(x) for x in HERE.iterdir() if x.is_file() and x.name!='manifest.json'})
    (HERE/'manifest.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
