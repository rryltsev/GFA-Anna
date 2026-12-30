"""Audit search coverage, source references, boundaries and formulas without reading target values."""
from pathlib import Path
import json,csv,re,itertools,hashlib
D=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf8'))
def lines(p):return [json.loads(x) for x in p.read_text(encoding='utf8').splitlines()]
def out(f,rows):
    with (D/f).open('w',encoding='utf-8-sig',newline='') as stream:
        w=csv.DictWriter(stream,list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
for f,h in read(D/'sha256.json').items():assert sha(D/f)==h
catalog=[
 ('Ag-Mg-Yb','Два известных структурных состава и Mg-богатая область. Непокрытый остаток треугольника.', '10.1515/znb-2012-0111, 10.1038/s41598-017-03643-7','indexes,msi'),
 ('Ag-P-Pt','Тройные фосфиды в справочнике. Установленных равновесий недостаточно даже в части бинарной стороны Pt–P.','MSI 20.30461.1.1, ISBN 978-3-11-031113-6','indexes'),
 ('Al-Co-Ho','Магнитокалорические свойства отдельных плавок и структурные определения не охватывают тройной состав.','10.1109/intmag.2018.8508395','re_handbooks,msi'),
 ('B-Co-Er','Индексированное издание по неравновесным аморфным сплавам не устанавливает полного равновесного сечения.','10.1007/10510374_132','langs_b,re_handbooks,msi'),
 ('Ca-Mg-Pd','Три тройные записи в структурном справочнике и Mg-богатый угол. Не получена топология равновесия всего треугольника.','ISBN 978-3-11-031113-6, 10.1038/s41598-017-03643-7','indexes'),
 ('Ce-Cu-Ga','Есть ссылка на 500 °C, рис. или таблица с полным списком не восстановлены. В автореферате 2013 г. отдельные составы Ce без сечения.','Шевченко и др., Вестник КГУ, Физика 28 (1987), 7–16. Krachan.pdf с.166 №147. 0413U005335, табл. 1.','cecu_ga,ukrla,kyiv,kyiv_archives,kyiv_final'),
 ('Cu-Mg-Yb','Эксперимент подтверждён в секторе 0–67 ат.% Cu, τ1 за пределами. В 2016 г. уточнены структуры двух близких к τ3 и τ6 составов.','10.1016/j.intermet.2008.08.004, 10.1021/acs.inorgchem.6b01315','indexes,supplement'),
 ('Cu-P-Pt','Проверены данные о фазах, наблюдавшихся в отдельных сплавах. Не идентифицированы все кристаллы и все равновесия.','10.34726/hss.2018.52240, §1.6.3, p.59–60','indexes'),
 ('Mg-Pd-Yb','Подтверждены две структуры. Покрытие областей сосуществования фаз не установлено.','10.1016/S0966-9795(02)00189-9, 10.1515/znb-2012-0111','indexes'),
 ('Mg-Yb-Zn','Разрез к Zn17Yb3. Тройная система Yb исключена из оптимизации в Zhu 2015 несмотря на её упоминание в заголовке.','10.1016/j.jallcom.2023.168930, https://publications.polymtl.ca/1798/','zn_mg,mzythesis'),
 ('Al-Fe-Nd','Полное экспериментальное сечение при 773 K. Подтверждено вторым чтением.','10.1007/s11669-013-0276-4, 10.1016/j.physb.2025.417722 Fig. 4b','ndfeal,nd773'),
 ('Cu-Ga-La','Полное экспериментальное сечение при 600 °C. Подтверждено вторым чтением.','https://nrat.ukrintei.ua/searchdoc/0413U005335/ с. 5–7','la_ga,ukrla,kyiv,mykh,nrat')]
coverage=[];indexed=[]
for i,(s,reason,src,files) in enumerate(catalog):
    docs=[D/f'oap{i}.json']
    if (D/f'oap{i}b.json').exists():docs.append(D/f'oap{i}b.json')
    oa=[r for p in docs for r in read(p)['results']]
    cr=read(D/f'cr{i}.json')['message']['items']
    assert len(oa)==read(docs[0])['meta']['count']
    assert all((D/(f+'.jsonl')).exists() for f in files.split(','))
    coverage.append(dict(system=s,decision='accepted' if i>=10 else 'unverified',scope=reason,locator=src,searches=files,crossref=f'cr{i}.json',n_crossref=len(cr),openalex='|'.join(p.name for p in docs),n_openalex=len(oa)))
    for database,items in [('Crossref',cr),('OpenAlex',oa)]:
        for r in items:
            t=r.get('title') or ''
            if isinstance(t,list):t=t[0]
            parts=[r'(?<![A-Za-z])'+x+r'(?![A-Za-z])' for x in s.split('-')]
            triple=any(re.search(r'[\s–—−‐/-]*'.join(v),t) for v in itertools.permutations(parts))
            topic=bool(re.search('isotherm|equilibr|phase diagram|phase relation|constitutional|ternary system|phase compos|thermodynamic',t,re.I))
            indexed.append(dict(system=s,database=database,title=t,source=r.get('doi') or r.get('DOI') or r.get('id'),all_three_symbols=triple,topic_in_title=topic))
out('coverage.csv',coverage)
out('not_admitted.csv',[r for r in coverage if r['decision']=='unverified'])
out('index_hits.csv',indexed)
queries=[dict(log=p.name,line=i,query=q['q']) for p in sorted(D.glob('*.jsonl')) if p.name!='download.jsonl' for i,q in enumerate(lines(p),1)]
out('queries.csv',queries)
def clue(s,f,source,local,why):
    return dict(system=s,formula=f,source=source,locator=local,reason=why,used_for_H15=False)
out('unverified_additions.csv',[
    clue('Ce-Cu-Ga','CeCu5.68Ga7.32','https://nrat.ukrintei.ua/searchdoc/0413U005335/','nrp9.jpg, с.7 табл. 1','Тип NaZn13. Не приведён перечень всех фаз этой системы.'),
    clue('Ce-Cu-Ga','CeCu1.1Ga0.9','https://nrat.ukrintei.ua/searchdoc/0413U005335/','nrp9.jpg, с.7 табл. 1','Тип AlB2. Не приведён перечень всех фаз этой системы.'),
    clue('Cu-Mg-Yb','Yb2Cu1.83Mg','https://doi.org/10.1021/acs.inorgchem.6b01315','abstract, 2016, x=0.17','Тип Mo2FeB2. Близка к τ3 из сечения 2008 г., нельзя считать независимой добавочной фазой.'),
    clue('Cu-Mg-Yb','Yb9.034CuMg3.966','https://doi.org/10.1021/acs.inorgchem.6b01315','abstract, 2016, x=0.034','κ-фаза близка к τ6 из частичного сечения 2008 г. Отдельная структура не расширяет покрытие сечения.')])
assets=[]
for z in lines(D/'download.jsonl'):
    if z['status']!='ok':continue
    f=D/Path(z['path']).name
    assert f.exists() and sha(f)==z['sha256']
    assets.append(dict(file=f.name,url=z['url'],sha256=sha(f),retrieved=z['date'],type=z['content_type']))
out('assets.csv',assets)
print('queries',len(queries),'crossref',sum(x['n_crossref'] for x in coverage),'openalex',sum(x['n_openalex'] for x in coverage),'assets',len(assets))
print('triples in titles',[(r['system'],r['title'][:44]) for r in indexed if r['all_three_symbols'] and r['topic_in_title']])

