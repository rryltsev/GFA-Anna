from pathlib import Path as P
import csv, hashlib, json, re
from collections import defaultdict, Counter
base=P('../../..')
def csvread(p):
    with P(p).open(encoding='utf-8-sig') as fp:
        return list(csv.DictReader(fp))
def store(filename,table,head):
    with P(filename).open('w',encoding='utf-8-sig',newline='') as fp:
        wr=csv.writer(fp); wr.writerow(head.split(','));wr.writerows(table)
def read(name):
    return json.loads(P(name).read_text(encoding='utf-8-sig'))
def clean(s):
    return re.sub(r'^(?:https?://(?:dx\.)?doi.org/|doi:\s*)','',s.strip().lower())
idx=csvread('../../w06/minor/index.csv')
mask=set((base/'round8/mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines())
assert len(mask)==762 and len(idx)==10274 and idx[2675]['doi']=='10.1557/proc-806-mm2.8'
def filedoi(f):
    return {clean(r['doi']) for r in csvread(f)}-{''}
prior8=filedoi(base/'round8/light/index.csv')
prior6={clean(r['doi']) for r in idx}-{''}
prior3=filedoi('../../w03/light/citing.csv')
notes={f:f.read_text(encoding='utf-8-sig',errors='ignore').lower() for pat in ('expansion/**/*.md','round*/**/*.md','literature_request/*.md') for f in base.glob(pat) if 'w07' not in f.parts}
def prior_notes(doi):
    return '|'.join(f.relative_to(base).as_posix() for f,txt in notes.items() if doi and doi in txt)
def light(s):
    return bool(re.search('magnesium|calcium|strontium|ytterbium|zinc',s,re.I) or re.search(r'(?:^|[^a-z])(?:Ca|Mg|Sr|Yb|Zn)(?:[^a-z]|$)',s))
def related(s):
    return bool(re.search(r'bmg|glass|amorph|eutectic|metallic|非晶',s,re.I)) and not bool(re.search('ceramic|aluminosilicate|glass fiber|MgO|CaO|SrO|ZnO|glassy carbon|chalcogenide',s,re.I))
subset=[]
for i,r in enumerate(idx):
    if not light(r['title']) and not set(r['symbols'].split('-'))&{'Ca','Mg','Sr','Yb','Zn'}:continue
    subset.append([i,r['doi'],r['title'],r['symbols'],int(r['symbols'] in mask),int(related(r['title'])),prior_notes(clean(r['doi']))])
store('local_index.csv',subset,'index0,doi,title,symbols,exact_mask_key,keyword,prior_notes')
src=defaultdict(set);title={};year={};s2only=[]
for k,doi in read('seeds.json').items():
    a=P(k+'_oc.json')
    if a.is_file():
        for rec in read(a):
            d=re.search(r'doi:(\S+)',rec['citing'])
            if d:src[clean(d.group(1))].add(k+'_OC')
    b=P(k+'_s2.json')
    if b.is_file():
        for rec in read(b)['citations']:
            d=clean((rec.get('externalIds') or {}).get('DOI',''))
            if not d:
                s2only.append([k,rec['paperId'],rec['title']]);continue
            src[d].add(k+'_S2')
            title[d]=rec['title'] or '';year[d]=rec.get('year') or ''
for r in idx:
    if r['doi'] and clean(r['doi']) in src and not title.get(clean(r['doi'])):title[clean(r['doi'])]=r['title']
for r in csvread(base/'round8/light/index.csv'):
    if r['doi'] and clean(r['doi']) in src and not title.get(clean(r['doi'])):title[clean(r['doi'])]=r['title']
unmatched=sorted(d for d in src if not title.get(d))
P('mismatch.json').write_text(json.dumps(unmatched,indent=1),encoding='utf8')
for i,d in enumerate(unmatched):
    for f in [P(f'ref{i:03d}.json'),P(f'oa{i:03d}.json')]:
        if not f.is_file():continue
        data=read(f)
        if 'message' in data:
            m=data['message'];assert clean(m['DOI'])==d
            title[d]=' '.join(m.get('title',[]))
            year[d]=m.get('published',{}).get('date-parts',[['']])[0][0]
        else:
            assert clean(data['doi'])==d
            title[d]=data.get('display_name','')
            year[d]=data.get('publication_year','')
        if title.get(d):break
out=[]
for d in sorted(src):
    t=title.get(d,'') or ''
    out.append([d,t,year.get(d,''),int(light(t)),int(related(t)),int(d in prior8),int(d in prior3),int(d in prior6),prior_notes(d),' '.join(sorted(src[d]))])
store('citing.csv',out,'doi,title,year,light,topic,in_round8_index,in_w03_citing,in_w06_index,prior_notes,refs')
store('no_doi.csv',s2only,'seed,semantic_scholar_id,title')
print('Previous index',len(idx),'light candidates',len(subset),'keyword',sum(r[5] for r in subset))
print('Citing DOIs',len(out),'S2',sum(bool('_S2' in r[-1]) for r in out),'OC',sum(bool('_OC' in r[-1]) for r in out),'missing',sum(not r[1] for r in out),'S2 rows without DOI',len(s2only),'new DOI vs all 3',sum(not any(r[5:8]) for r in out))
print('Potential',sum(r[3] and r[4] for r in out),'unseen',sum(r[3] and r[4] and not any(r[5:9]) for r in out))
