"""Recheck displayed Miedema Calculator 4.3 data and compare with chapter 1.
Usage: python -B audit/Calculator/compare.py. Standard library, no external app.
"""
from pathlib import Path
import csv, math
from statistics import fmean
from formula import calc
D=Path(__file__).resolve().parent
DB=('Mied89','ZSL07')
ITEMS=('Chem','Alonso','Orig','ZSL','ZRF')
COLUMNS=[d+'_'+k for d in DB for k in ITEMS]
def read(file):
    with (D/file).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def save(file,rs):
    with (D/file).open('w',encoding='utf8',newline='') as fp:
        w=csv.DictWriter(fp,rs[0].keys(),lineterminator='\n')
        w.writeheader()
        for r in rs:w.writerow({k:format(v,'.13g') if isinstance(v,float) else v for k,v in r.items()})
def number(v):return float(v.replace(',','.')) if v else ''
params={(r['pair'],r['db']):r for r in read('parameters.csv')}
def predict(pair,db,y):
    p=params[pair,db]
    def side(letter):return [float(p[k+letter]) for k in ('phi','n','v','r','a')]
    assert float(p['Htrans'])==0
    return calc(side('A'),side('B'),1-y,*map(float,[p['P'],p['Q'],p['R']]),scale=bool(int(p['scale'])))
def record(pair,y):
    return {db+'_'+k:v for db in DB for k,v in predict(pair,db,y).items() if k in ITEMS}

def main():
    if not __debug__:raise ValueError('Use enabled assertions')
    profiles=read('compound.csv')
    chemicals=read('amorphous.csv')
    check=[]
    def compare(r,labels,src):
        actual=predict(r['pair'],r['db'],float(r.get('xB',.5)))
        for k in labels:
            q=float(r[k])
            e=actual[k]-q
            assert abs(e)<=.000000501,(r,k,e)
            check.append(dict(source=src,id=r.get('id',''),pair=r['pair'],db=r['db'],field=k,display=q,replay=actual[k],error=e))
    for r in params.values():compare(r,['Gamma','AB','BA'],'parameters')
    for r in profiles:compare(r,['Orig','ZSL','ZRF','ScZSL','ScZRF'],'compound')
    for r in chemicals:
        compare(r,['Chem','Alonso'],'amorphous')
        for tail,k in [('M','Chem'),('A','Alonso')]:
            assert abs(float(r['total_'+tail])-float(r['topo_'+tail])-float(r[k]))<1.01e-6
    save('checks.csv',check)
    print(len(check),max(abs(r['error'])for r in check))
    plot={r['idx']:r for r in read('../BinarySources/archive_points.csv')}
    ref={r['system']:r for r in read('../BinarySources/chart_centers.csv')}
    with (D/'../Assignment/Miedema_157.csv').open(encoding='utf-8-sig',newline='') as fp:
        master=list(csv.reader(fp,delimiter=';'))[1:]
    assert len(master)==157
    result=[]
    for v in master:
        i,stage,pair=v[:3]
        if stage=='3':continue
        x,T,M,tol=map(number,v[4:8])
        p=plot[i]
        assert p['system']==pair and x==float(p['xB']) and M==float(p['M_archive'])
        def matching(data):
            rs=[r for r in data if r['id']==i]
            assert all(pair==r['pair'] and x==float(r['xB'])for r in rs)
            return sorted(r['db']for r in rs)
        direct=matching(profiles)
        if direct:assert direct==list(DB)
        if stage=='1':assert direct
        item=dict(id=i,stage=stage,pair=pair,xB=x,T=T,M=M,tol=tol,plot=float(p['H_plot']),table=number(v[10]),
                  V2=number(v[11]),direct_compound='both' if direct else '',direct_chemical='|'.join(matching(chemicals)))
        item.update(record(pair,x))
        result.append(item)
    assert len(result)==46 and sum(r['stage']=='1' for r in result)==8
    assert sum(bool(r['direct_compound'])for r in result)==9
    assert len({r['id']for r in chemicals})==7
    save('calculator46.csv',result)
    centers=[]
    for pair in sorted({r['pair']for r in result}):
        row=ref[pair]
        centers.append(dict(pair=pair,xB=.5,plot=float(row['H_graph_50']),table=float(row['H_table_1321']),**record(pair,.5)))
    save('centers.csv',centers)
    summary=[]
    for name in ['all','stage1']+sorted({r['pair']for r in result}):
        part=[r for r in result if name=='all' or name==r['pair'] or (name=='stage1' and r['stage']=='1')]
        for key in COLUMNS+['V2','plot']:
            dif=[r[key]-r['M'] for r in part]
            summary.append(dict(group=name,method=key,n=len(part),matches=sum(abs(e)<=r['tol']+1e-10 for e,r in zip(dif,part)),
                                MAE_archive=fmean(map(abs,dif)),max_archive=max(map(abs,dif)),bias_archive=fmean(dif),
                                MAE_plot=fmean(abs(r[key]-r['plot'])for r in part)))
    save('comparison_summary.csv',summary)
    dist=[]
    for r in result:
        k=min(COLUMNS,key=lambda s:abs(r[s]-r['M']))
        same=[s for s in COLUMNS if abs(r[s]-r['M'])<=r['tol']+1.e-10]
        rev=record(r['pair'],1-r['xB'])
        dist.append(dict(id=r['id'],pair=r['pair'],xB=r['xB'],M=r['M'],tol=r['tol'],matches='|'.join(same),
                    nearest_for_diagnosis_only=k,nearest_minus_archive=r[k]-r['M'],
                    reversed_matches='|'.join(s for s in COLUMNS if abs(rev[s]-r['M'])<=r['tol']+1.e-10)))
    save('residuals.csv',dist)
    print('Matches',[(r['id'],r['matches'])for r in dist if r['matches']])
    print('Reversed',[(r['id'],r['reversed_matches'])for r in dist if r['reversed_matches']])
    for z in summary[:12]:print(z['method'],z['matches'],round(z['MAE_archive'],4),round(z['MAE_plot'],4))
if __name__=='__main__':main()
