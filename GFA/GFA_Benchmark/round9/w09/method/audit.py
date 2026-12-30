"""Replay local inputs only, including unsuccessful acquisition records."""
from round9.w09.plan import P,D,sha,js,write,pd,np,sys,R
from round9.w09.method.net import pending
from urllib.parse import parse_qs,urlparse
import json,re
A=D/'method'
inputs=[P('round9/w06/minor/index.csv'),P('round9/w08/union.csv'),P('round9/w08/cross/next.csv'),P('round5/light/CN104046929B.pdf'),P('expansion/rare/S0966979512003688-gr3.jpg')]
def put(n,s):
    p=A/n
    if '--record'in sys.argv and not p.exists():p.write_text(s,encoding='utf8')
    assert p.read_text(encoding='utf8')==s
def table(n,t):put(n,t.to_csv(index=False,lineterminator='\n'))
def methods():
    logs=[json.loads(x)for x in (A/'access.jsonl').read_text(encoding='utf8').splitlines()]
    saved={}
    for x in logs:
        if x.get('sha256'):
            assert sha(A/x['name'])==x['sha256']
            saved[x['name']]=x
    raw=sorted(A.glob('s[0-9]*.json'),key=lambda p:int(p.stem[1:]))
    assert {p.name for p in raw}=={f for f in saved if re.fullmatch(r's[0-9]+.json',f)}
    papers={};queries={};dcount={};hits=0
    for file in raw:
        no=int(file.stem[1:])
        main=js(file)
        assert int(main['total'])==len(main['data'])
        dcount[no]=len(main['data'])
        for r in main['data']:
            i=r['paperId'];hits+=1
            queries.setdefault(i,[]).append(str(no))
            papers[i]=r
    req=[]
    for x in logs:
        u=x['url']
        if 'semanticscholar.org'not in u:continue
        k=int(x['name'][1:-5])
        req.append([k,parse_qs(urlparse(u).query)['query'][0],x.get('status',x.get('error')),dcount.get(k,'')if x.get('sha256')else ''])
    table('queries.csv',pd.DataFrame(req,columns=['number','query','status','hits']))
    known=[set(pd.read_csv(file).doi.str.lower())for file in inputs[:2]]
    rows=[]
    for j,(k,r) in enumerate(papers.items()):
        doi=(r.get('externalIds')or {}).get('DOI','').lower().strip()
        rows.append([j,k,doi,r.get('year')or '',r['title'],int(bool(r.get('abstract'))),'|'.join(queries[k]),*[int(doi in prev)for prev in known],(r.get('openAccessPdf')or {}).get('url','')])
    t=pd.DataFrame(rows,columns='index paper_id doi year title abstract query w06 w08 url'.split())
    table('papers.csv',t)
    cand=pd.read_csv(A/'screen.csv',keep_default_na=False)
    assert set(t[t.title.str.contains(r'\bternary\b',case=False)].index)==set(cand['index'])
    mask=set((R/'mining/excluded.txt').read_text().splitlines())
    for v in cand.itertuples():
        if 'mask'in v.reason and 'unmasked'not in v.reason:
            assert set(v.system_or_type.split('|'))<=mask
    assert t.doi[0]==js(A/'ref2.json')['message']['DOI']
    assert t.doi[19]=='10.1016/j.intermet.2012.09.015'
    doi=set(t.doi)-{''}
    novel=doi-set.union(*known)
    print(len(logs),'attempts',len(saved),'distinct files',len(req),'S2 attempts',len(raw),'saved',hits,'occurrences',len(t),'papers',len(doi),'DOI',len(novel),'outside two indexes',t.abstract.sum(),'abstracts')
    assert len(t)==343 and hits==672 and len(doi)==309 and len(cand)==21
    pat=pd.read_csv(A/'patents.csv')
    assert pat.publication.tolist()==pending()
    groups={x['k']for x in js(A/'web.json')}
    for v in pat.itertuples():
        assert set(v.web_group.split('|'))<=groups and v.target in v.link or v.publication in ['US7935198B2','CN102021502B']
    web=js(A/'web.json')+js(A/'extra_web.json')
    urls=[y[2]for x in web for y in x['results']]
    print(len(web),'groups',len(urls),'results',len(set(urls)),'different URLs')
    for i in range(8):assert js(A/f'ref{i}.json')['message']['DOI'].startswith('10.')
def document():
    import pymupdf
    recs=[
        ('Sm',A/'CN102605299A.pdf',10,[
            (5,'method','§§0022–0025. Две отливки каждого из сплавов Sm56Al26Co18 и Gd56Al26Co18. Отверстие трубки Ø2 мм и стержень Ø2 мм указаны раздельно. Повторное плавление после очистки первой отливки.'),
            (6,'table','Таблица 1. Для Sm после переплава Tg и Tx меняются от 553 и 613 до 561 и 626 K. Для Gd значения меняются от 590 и 655 до 594 и 660 K.'),
            (9,'figure','Рис. 5. Рентгенограммы четырёх поперечных сечений. Широкие гало, отдельных острых максимумов не видно.'),
            (10,'figure','Рис. 6 и 7. Сопоставлены температуры двух циклов для Gd и Sm. Толщина и диаметр в опыте не варьировались по этим кривым.')]),
        ('Ce',inputs[3],21,[
            (4,'method','§§0011–0022. Номинал Ce70Ga8Cu22. Чистота Ce по XRF, 12 партий. Таблица 1 содержит массовые проценты в исходном церии. Аргон и водоохлаждаемая медная форма, всасывание.'),
            (5,'table','Таблица 2. Примеси исходного церия по ICP. В строке 12 пять порогов <0,001 мас.%. §0025 задаёт сопоставление двух ближайших размеров по XRD.'),
            (6,'table','§§0041–0046. Партия 1, 93,94 мас.% Ce. Диаметр 1,5 мм аморфный, при 2 мм пики. Плавление выше шкалы 500 °C, значения Tm и Tl не указаны.'),
            (7,'table','§0049. Партия 2, 96,15 мас.% Ce, достигнуто 20 мм. Форма большего размера недоступна. Таблица 4 даёт нижнюю границу.'),
            (8,'table','Таблицы 5 и 6. Партия 3 также имеет ≥20 мм. Для партии 12 даны Tg 63 °C и Tx 127 °C при указанной ширине 65 K. Прямая разность целых чисел равна 64 K.')])]
    z=[];files=[];doc='# Выборочное чтение таблиц патентов\n\nОбработаны страницы, относящиеся к условиям приготовления и размеру. Номера соответствуют PDF. Записи передают прочитанные данные в сокращении.\n'
    for tag,p,n,entries in recs:
        with pymupdf.open(p) as file:assert len(file)==n
        pages=[v[0] for v in entries]
        import os
        source=P(os.path.relpath(p,A)).as_posix()
        files.append(dict(pdf=source,sha256=sha(p),pages=n,requested=pages,processed=pages,gaps=[]))
        doc+='\n## ['+p.stem+']('+source+')\n'
        for i,k,c in entries:
            asset=f'{tag}{i}.jpg';assert (A/asset).stat().st_size>5000
            z.append(dict(id=f'{tag}_{i}',source=source,page=i,order=1,type=k,content=c,asset=asset))
            doc+='\n[С. '+str(i)+']('+asset+') '+c+'\n'
    put('blocks.jsonl',''.join(json.dumps(a,ensure_ascii=False)+'\n' for a in z))
    put('document.md',doc)
    m=dict(method='builtin_vlm',reason='Local processing only, selected patent pages and small labels require visual verification',sources=files,schema=list(z[0]),files=['blocks.jsonl','document.md','ce.csv','sm.csv','zhou.csv'],checks=['local visual inspection','independent second reading of diameters','all published temperature labels in Sm and Gd','purity and diameter alignment against article figures, temperature axis calibration','mass closure and limits checked without rescaling the Ce data'],scope='selected pages only')
    put('extraction.json',json.dumps(m,indent=2,ensure_ascii=False)+'\n')
def main():
    methods();document()
if __name__=='__main__':main()

