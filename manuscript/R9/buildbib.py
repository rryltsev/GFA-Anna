import pathlib,json,re,html,csv
p=pathlib.Path(__file__).resolve().parent
metadata=json.loads((p/'bibliography.json').read_text(encoding='utf8'))
def raw(i):return metadata[i]
def author(r):
    fam,giv=map(lambda x:re.sub(r'[\u3400-\u9fff]','',html.unescape(r[x])).strip(),('family','given'))
    if fam.isupper():fam=fam.title()
    if fam=='Lisboa':return 'Sá Lisboa R.D.'
    if fam=='Oliveira':return 'de Oliveira M.F.'
    if fam=='Bobadilla':return 'Bashualdo Bobadilla R.D.'
    init=''.join('-'.join(item[0].upper()+'.' for item in token.split('-') if item) for token in re.split(r'[\s.]+',giv) if token)
    return fam+' '+init
refs={}
for i in range(40):
    if i in [12,24,39]:
        a=raw(i)['data']['attributes']
        by={12:'Wang A.Y.-T., Kauwe S.K., Murdock R.J., Sparks T.D.',24:'Evans M., De Breuck P.-P.',39:'Tiwari R.'}[i]
        nm=a['titles'][0]['title']
        if i==12:nm=nm.replace('"Compositionally','“Compositionally').replace(')"',')”')+' [Веса модели]. Версия 2'
        refs[a['doi'].lower()]=f"{by} {nm} // Zenodo. — {a['publicationYear']}."
        continue
    a=raw(i)['message']
    names=[author(r) for r in a['author']]
    by=', '.join(names) if len(names)<=10 else ', '.join(names[:3])+', et al.'
    nm=html.unescape(a['title'][0]).strip().rstrip('.')
    jr=html.unescape(a['container-title'][0])
    if i==18:jr='Materials Transactions'
    yr=str(a['published']['date-parts'][0][0])
    vol=a['volume']
    issue=a.get('issue','').replace('-','–')
    page=a.get('page',a.get('article-number','')).replace('-','–')
    assert page
    parts=[f'{by} {nm} // {jr}.',yr+'.','Vol. '+vol+'.']
    if issue and (issue!='1' or jr=='Chinese Physics B'):parts.append('No. '+issue+'.')
    parts.append(('P. ' if '–' in page else 'Art. ')+page+'.')
    refs[a['DOI'].lower()]=' — '.join(parts)
refs['cn101736209b']='Wang J.Q., Bai H.Y., Wang W.H., Zhao D.Q., Pan M.X. Ytterbium-based bulk amorphous alloy and preparation method thereof // Патент КНР CN 101736209 B. — Опубл. 15.06.2011.'
for name,field in [('evidence/tables/coverage.csv','doi'),('results/labels.csv','source_group')]:
    with (p.parents[1]/'gfa_r9'/name).open(encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            if r[field]:assert r[field].lower() in refs,r[field]
assert len(refs)==41
(p/'refs.json').write_text(json.dumps(refs,ensure_ascii=False,indent=2),encoding='utf8')
print('\n'.join(f'{i} {s}' for i,s in enumerate(refs.values())))
