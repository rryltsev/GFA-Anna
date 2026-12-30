"""Keep additional compositions in an already represented system separate."""
from pathlib import Path as P
import re,csv,hashlib,json
import pymupdf as fitz
def text_at(f,n):
    with fitz.open(f) as d:
        return ' '.join(d[n-1].get_text().replace('\xad','').split())
def checksum(f):
    return hashlib.sha256(P(f).read_bytes()).hexdigest()
def composition(f):
    c=re.findall(r'([A-Z][a-z]?)([\d.]+)',f)
    assert set(e for e,v in c)=={'Mg','Yb','Zn'}
    assert abs(sum(float(v) for e,v in c)-100)<0.01
    return tuple(sorted((e,float(v)) for e,v in c))
def read(f,sep=','):
    with P(f).open(encoding='utf-8-sig',newline='') as a:return list(csv.DictReader(a,delimiter=sep))
def write(f,head,rows):
    with P(f).open('w',encoding='utf-8-sig',newline='') as a:
        w=csv.writer(a);w.writerow(head.split(','));w.writerows(rows)
old=P('../../w06/phase')
use={v['path']:v for v in map(json.loads,(old/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()) if v.get('path') in ['kur18s3.pdf','kur18s3si.pdf']}
sources=[]
for k,v in use.items():
    assert v['sha256']==checksum(old/k);sources.append([str(old/k),v['sha256'],v['url']])
a,b=old/'kur18s3.pdf',old/'kur18s3si.pdf'
c=P('../../../round4/phases/mzy.pdf')
url='https://www.research-collection.ethz.ch/server/api/core/bitstreams/07579512-fbf5-41cf-9176-86fdb485473d/content'
assert 'mzy.pdf,'+url+','+checksum(c) in (c.parent/'assets.csv').read_text(encoding='utf-8-sig')
sources.append([str(c),checksum(c),url])
assert 'Via suction casting of Mg69Zn27Yb4 into cylindrical molds' in text_at(a,3)
assert 'critical diameter of 1 mm' in text_at(a,3)
assert 'Mg69Zn27Yb4 rod cast to 1 mm diameter' in text_at(b,4)
assert 'Mg67.5Zn27.7Yb4.8' in text_at(c,5)
assert 'Mg68.6Zn26.7Yb4.7' in text_at(c,5)
assert 'cast into cylindrical copper mold' in text_at(c,9)
assert 'Rods with 1 mm in diameter were identified as fully amorphous by XRD analysis' in text_at(c,9)
assert all(f in text_at(c,10) for f in ['Mg67.5Zn27.7Yb4.8','Mg68.6Zn26.7Yb4.7'])
series='Mg-Yb-Zn'
assert series not in P('../../../round8/mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines()
records=[r for r in read('../../../round8/observations.csv') if r['system']==series]
prior={composition(r['formula']) for r in records}
assert len(prior)==16
head=P('../../w06/ni/reserve.csv').read_text(encoding='utf-8-sig').splitlines()[0]
pri='Kurtuldu et al. 2018, DOI 10.1073/pnas.1717941115, p. 6125 below Fig. 3. SI p. 4 Fig. S3'
first='Авторский критический диаметр. Всасывающее литьё в цилиндрические формы. В приложении XRD Cu Kα по поперечному сечению стержня 1 мм, гало без явных узких пиков. Отдельное измерение на клине не использовано.'
rows=[[series,'Mg69Zn27Yb4','exact','1',use['kur18s3.pdf']['url']+'#page=3',pri,first,'Kurtuldu2018_suction_cylindrical_XRD','K18_main_3.png|K18_4.png',use['kur18s3si.pdf']['url']+'#page=4']]
for label,f,z in [('E_stable','Mg68.6Zn26.7Yb4.7',870),('4','Mg67.5Zn27.7Yb4.8',700)]:
    loc='Kurtuldu & Bernet 2023, DOI 10.1016/j.jallcom.2023.168930. pp. 4, 8 §3.5, 9 conclusion. Alloy '+label
    msg=f'Цилиндрическая медная форма. По тексту стержень 1 мм полностью аморфный по XRD. Индивидуальная дифрактограмма стержня не приведена, критический диаметр не указан. На рис. 8 показана толщина клина {z} мкм.'
    rows.append([series,f,'bound','>=1',url+'#page=9',loc,msg,'KurtulduBernet2023_cylindrical_Cu_XRD','MZY23_5.png|MZY23_9.png|MZY23_10.png',''])
assert len({composition(r[1]) for r in rows}-prior)==3
assert all(P(p).is_file() for r in rows for p in r[8].split('|'))
write('extra.csv',head,rows)
write('extra_sources.csv','local_path,sha256,url',sources)
write('reserve.csv',head,[])
print('Mg-Yb-Zn repeated, +3 distinct formulations. 1 exact and 2 lower bounds. No independent new family.')
