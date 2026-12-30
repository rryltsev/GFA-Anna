"""Unit reconciliation with WO2019038415A1. No casting sizes inferred."""
from round8.strict import P,sha,parse
import numpy as np,pandas as pd,sys,json
d=P('round9/w06/nbni')
def check():
    get=lambda n:json.loads((d/n).read_bytes())
    for r in map(json.loads,(d/'access.jsonl').read_text().splitlines()):
        if r.get('sha256'):assert sha(d/r['name'])==r['sha256']
    u=pd.read_csv('round9/w04/pt/sulfur.csv')
    u=u.loc[u.ternary.notna()]
    assert len(u)==55 and u.number.is_unique
    blocked=P('round8/mining/excluded.txt').read_text().splitlines()
    M=dict(Nb=92.90637,Ni=58.6934,Ti=47.867,Pd=106.42,S=32.06)
    pages={1:16,8:17,59:18,314:23,365:24,416:25}
    rows=[];levels=[]
    controls={31:('Grund2024',dict(Nb=39,Ni=58,S=3)),11:('Ruschel2025',dict(Nb=36.86,Ni=60.14,S=3)),410:('Kuball2018',dict(Ti=75,Ni=17,S=8))}
    for v in u.itertuples():
        p=parse(v.composition)
        E=sorted(p);assert '-'.join(E)==v.ternary and len(E)==3
        a=np.array([p[k]for k in E]);assert abs(a.sum()-100)<.011
        mass=np.array([M[k]for k in E]);b=a/mass;b=100*b/b.sum()
        back=b*mass;back*=100/back.sum()
        assert max(abs(back-100*a/a.sum()))<1e-9
        page=pages[max(n for n in pages if n<=v.number)]
        assert (d/f'wo_{page}.png').exists()
        rows.append([v.number,page,v.ternary,v.composition,*a,*b,*mass,int(v.ternary in blocked),''])
        if v.number in controls:
            label,z=controls[v.number]
            x=np.array([z[k]for k in E]);assert x.sum()==100
            calc=x*mass;calc=100*calc/calc.sum()
            diff=max(abs(x-b));assert diff<.015
            levels.append([v.number,label,v.ternary,*x,*calc,*a,diff,max(abs(a-calc)),int(max(abs(a-calc))<=.005)])
    assert len(rows)==55 and sum(x[-2]for x in rows)==20
    assert len(levels)==3 and levels[0][-1]==0 and levels[1][-1]==1
    assert len({tuple(round(x,5)for x in r[7:10])for r in rows if r[2]=='Pd-S-Ti'})==5
    def save(n,s): 
        if '--record'in sys.argv:
            assert not(d/n).exists();(d/n).write_bytes(s.encode())
        assert (d/n).read_bytes()==s.encode()
    for n,values,columns in [('units',rows,'number pdfpage order wt_formula wt_1 wt_2 wt_3 at_1 at_2 at_3 mass_1 mass_2 mass_3 excluded Dmax_mm'),('matches',levels,'number comparison order reference_at1 reference_at2 reference_at3 predicted_wt1 predicted_wt2 predicted_wt3 reported_wt1 reported_wt2 reported_wt3 max_diff_at max_diff_wt all_within_0.005wt')]:
        save(n+'.csv',pd.DataFrame(values,columns=columns.split()).to_csv(index=False,float_format='%.7f',lineterminator='\n'))
    sources={'wo':('wo.pdf','https://patentimages.storage.googleapis.com/10/18/f5/affa3f944aa5fb/WO2019038415A1.pdf'),'rus':('../ni/RuschelDNB.pdf','https://d-nb.info/1378887891/34')}
    notes=[('wo',16,15,'Пример 5C, навески в граммах. Пример 6, табл. 1, сплавы 2–5.'),
      ('wo',17,16,'Продолжение табл. 1. № 11 содержит Nb 48,57, Ni 50,06 и S 1,37. № 31 содержит Nb 50,86, Ni 47,79 и S 1,35.'),
      ('wo',18,17,'Продолжение табл. 1, строки 59–79 для сопоставления с Ni–Pd–S.'),
      ('wo',23,22,'Строки для Pd–S–Ti 332, 344, 348, 359, 361. Для № 348 Ti 61,08, Pd 33,48 и S 5,44.'),
      ('wo',24,23,'В № 410 Ti 74,11, Ni 20,6 и S 5,29. Крайние тройки страницы 372 и 415.'),
      ('wo',25,24,'В № 416 и 417 тройки Ni–S–Ti. Маркировка 423 повторена дважды, 424 отсутствует.'),
      ('wo',26,25,'Пункт 1. Указаны Gew.%, сумма с примесями 100 массовых процентов.'),
      ('rus',79,49,'§ 2.5. Для Ni–Nb–S приведены ссылки [152,205].'),
      ('rus',80,50,'Табл. 2.1, верхний блок. (Ni62Nb38)97S3 при 3 мм со звёздочкой, неопубликованный результат LMW. Обозначена толщина. Основной текст ссылается на [205].'),
      ('rus',286,256,'Ссылка 152 указывает на работу Kuball и соавторов, Scripta Materialia 146.'),
      ('rus',290,260,'Ссылка 205 указывает на работу Grund и соавторов, APL Materials 12.')]
    blocks=[];docs={}
    for k,n,pr,t in notes:
        p,url=sources[k]
        name=f'wo_{n}.png'if k=='wo'else f'../minor/Ruschel_{n}.png'
        if k not in docs:docs[k]=dict(filename=p,url=url,sha256=sha(d/p),method='builtin_vlm',scope='selected evidence pages',requested=[],reviewed=[],gaps=[])
        docs[k]['requested'].append(n);docs[k]['reviewed'].append(n)
        blocks.append(dict(id=k+str(n),document=p,page=n,print_page=pr,order=1,type='text or table',content=t,asset=name,asset_sha256=sha(d/name)))
    save('blocks.jsonl',''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks))
    save('extraction.json',json.dumps(dict(documents=list(docs.values()),schema=list(blocks[0])),ensure_ascii=False,indent=1)+'\n')
    save('document.md','# Проверка исходных единиц и ссылок\n\n'+'\n\n'.join(f"## [{v['id']}, с. {v['print_page']}]({v['asset']})\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n')
    print('55 weight fractions converted, 35 outside exclusions, 3 approximate matches, no diameters assigned')
if __name__=='__main__':check()
