"""Offline bibliographic audit. Inputs are snapshots and previously frozen publications."""
from pathlib import Path
from collections import Counter, defaultdict
from xml.etree import ElementTree as ET
import csv,hashlib,html,json,re
D=Path(__file__).resolve().parent
def data(f):return json.loads((D/f).read_bytes())
def sha(f):return hashlib.sha256((D/f).read_bytes()).hexdigest()
def rows(f):
    with (D/f).open('r',encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def save(f,h,values):
    with (D/f).open('w',encoding='utf-8-sig',newline='') as w:
        o=csv.writer(w);o.writerow(h.split())
        for r in values:
            assert len(r)==len(h.split()),(h,r)
            o.writerow(r)
def fmt(s):return ' '.join(re.sub('<[^>]*>','',html.unescape(s)).split())
def doi(s):
    t=re.search(r'doi:(\S+)',s)
    return t.group(1) if t else ''
def omid(s):return re.search(r'omid:br/([0-9]+)',s).group(1)
def abstract(f):return data(f)['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']['description']['$']
P={int(r['№']):r for r in rows('prior.csv')}
assert sorted(P)==[21,51,52,61,62,104,105]
assert {r['Приоритет'] for r in P.values()}=={'Первая очередь'}
def review():
    # Numeric codes are for retrieval only. No changes to the live queue.
    items=[
      (104,1,'Оригинал исторической схемы для единственной принятой H15-системы. Проверить охват, температуру, жидкость, состав борсодержащей фазы и растворимость Co в WB. Новую систему не даёт.','97(5), 1459–1468, начать с с. 1466 по ссылке Bartsch [5].'),
      (61,1,'Схема обогащённого Ho угла. Нужна расшифровка областей и положения Ho6Co2Al после отжига. Полный треугольник не ожидается.','Т. 758, 122–130, подписи и текст к рис. 1–3, таблицы фаз Ho при 600 °C.'),
      (21,1,'Экспериментальная изотерма 400 °C. В пределах до 67 ат.% Cu находятся все 28 наблюдений, но угол Cu исключён. Нужны границы растворов и исходные данные τ3, τ6.','16(11–12), 1285–1291, рис. 1, составы сплавов и фаз, коноды, пределы растворимости.'),
      (105,1,'Читать вместе с №104 для проверки W3CoB3 и предположения об избытке B. В CIF нет количественного свидетельства удвоения числа атомов B. Работа о структуре, не новая изотерма.','100(3), 844–850, уточнение позиций, отличия от ранних формул и условия получения.'),
      (51,2,'Экспериментальные составы уже известны из аннотации, CIF и приложения. Уточнить связь с τ3 и τ6 из №21, а также температуры. Нет признаков исследования всего треугольника.','55(16), 8174–8183, синтез, EPMA и порошковая дифракция для Yb2Cu1.83Mg, монокристалл κ-фазы.'),
      (62,2,'Диапазон для Ho отдельно не установлен. Монокристаллическое уточнение x=0,02(1) выполнено для Y. Проверить ряд Ho после №61. Полное сечение не ожидается.','73(11), 927–942, отжиг и порошковые данные для Ho. Диссертация Stegemann, с. 191–210 и 428–450.'),
      (52,2,'Метастабильная фаза и продукты отжига со стороны Zn. Уточнить только измеренные составы фаз и отличия от японских сообщений. Изотермы всего треугольника не заявлено.','86(3–5), 361–366, отжиг, 1/1 и Z. Сравнить опыт с 631 °C и 69 ч из сообщения 2004 г.')]
    out=[]
    for n,priority,reason,page in items:
        r=P[n];url=r['Ссылка'];assert url.lower()=='https://doi.org/'+r['DOI'].lower()
        out.append([n,r['DOI'],{1:'Первая очередь',2:'Вторая очередь'}[priority],reason,url,page])
    save('review.csv','no doi priority reason url locator',out)
    assert len(rows('review.csv'))==7
    print('Priority',Counter(r[2] for r in out))

def oc():
    index={};seen=defaultdict(list);details=[];dc=Counter()
    for f in sorted(D.glob('meta[0-9]*.json')):
        for m in data(f):
            k=omid(m['id'])
            if k in index:
                prior=index[k][0]
                assert {e for e in prior if prior[e]!=m[e]}=={'venue'}
                assert 'Proceedings Of The National Academy' in m['venue']
            index[k]=(m,f.name)
    confirmed={}
    for n,q in sorted(P.items()):
        inbound=data(f'oc{n}.json')
        for e in inbound:
            assert doi(e['cited']).lower()==q['DOI'].lower()
            k=omid(e['citing']);seen[k].append(n)
            m,f=index[k];d=doi(m['id'])
            assert d and (not doi(e['citing']) or doi(e['citing']).lower()==d.lower())
            confirmed[k]=d;dc[n]+=1
            details.append([n,q['DOI'],e['oci'],k,d,m.get('pub_date',''),fmt(m['title']),'https://doi.org/'+d,f,sha(f)])
    assert set(index)==set(seen)
    titles=[(k,confirmed[k],fmt(index[k][0]['title'])) for k in sorted(seen)]
    assert all(t for _,_,t in titles)
    assert len(seen)==146 and len(details)==162
    save('citations.csv','no target_doi oci citing_omid citing_doi date title url asset sha256',details)
    out=[]
    for k,d,t in titles:
        group=('MSI' if d.startswith('10.7121/') else
               'priority_item' if d.lower() in [v['DOI'].lower() for v in P.values()] else
               'phase_or_thermodynamics' if re.search(r'isotherm|diagram|thermodynamic|phase [er]|solidus|liquidus',t,re.I) else 'other')
        out.append([k,d,t,'|'.join(map(str,seen[k])),group])
    save('title_index.csv','omid doi title target_numbers group',out)
    print('Citations:',len(details),'titles',len(titles),'DOIs',len(set(d.lower() for k,d,t in titles)),dc)
    print('MSI:',[r[2] for r in out if r[4]=='MSI'])
    # Queue items are repeated only as bibliographic links, not as independent outcomes.
    assert 21 in next(v for k,v in seen.items() if confirmed[k].lower()==P[51]['DOI'].lower())
    assert 61 in next(v for k,v in seen.items() if confirmed[k].lower()==P[62]['DOI'].lower())

def field(r,a,b='a'):
    return '|'.join(s.text or '' for s in r.findall('{*}datafield[@tag="%s"]/{*}subfield[@code="%s"]'%(str(a),b))).strip()
def cfield(r,a='001'):return r.findtext('{*}controlfield[@tag="%s"]'%a)
def serial(f):
    for c in ET.parse(D/f).findall('.//{*}collection'):
        b=c.find('{*}record[@type="Bibliographic"]')
        for h in c.findall('{*}record[@type="Holdings"]'):yield b,h
def holdings():
    # Only catalog records with a finite range including the target volume.
    ids={21:['061944831','1195085109'],51:['257932984','003283461'],52:['1313026336'],61:['794730124'],62:['452230217'],104:['806015101','1314008595'],105:['131563872X','097716057']}
    tags={21:'16.2008',51:'55.2016',52:'86.2006',61:'758.2018',62:'73.2018',104:'97.1966',105:'100.1969'}
    add=[];ja=[]
    for n,ids_ in ids.items():
        fn={104:'../../w13/maps/OldChemzdb.xml',105:'../../w13/maps/MhChemzdb.xml'}.get(n,f'zdb{n}.xml')
        bodies={cfield(h):(b,h) for b,h in serial(fn)}
        for i in ids_:
            b,h=bodies[i]
            lib=field(h,852);shelf=field(h,852,'c');r=field(h,866);note=field(h,866,'z')
            assert shelf and r and field(b,338)=='Band'
            zdb=field(b,'016').split('|')[0]
            fact='reading_room_only' if 'nur vor Ort' in note else 'holding_only'
            add.append([n,tags[n],lib,shelf,r,note,fact,i,zdb,field(b,'022').split('|')[0],'https://ld.zdb-services.de/resource/'+zdb,fn,sha(fn)])
        jf={104:'serialold.json',105:'serial104.json'}.get(n,f'serial{n}.json')
        y=tags[n].split('.')[1]
        journal=[r for r in data(jf)['items'] if r.get('prism:publicationDate','9999')<=y]
        assert len(journal)==1,(n,journal)
        j=journal[0]
        ncid=next(v['@value'] for v in j['dc:identifier'] if v['@type']=='cir:NCID')
        work=data(f'ci{n}.json').get('items',[])
        assert len(work)<=1
        ja.append([n,tags[n],j['title'],j['prism:publicationDate'],ncid,j['@id'],work[0]['@id'] if work else '',jf,sha(jf)])
    save('holdings.csv','no volume_year isil shelf range restrictions access holding_id zdb_id issn url source sha256',add)
    save('serials.csv','no volume_year journal start_year ncid catalog article_record source sha256',ja)
    print('MARC21 holdings',len(add),'Japanese serials',len(ja))
if __name__=='__main__':
    review()
    oc()
    holdings()
