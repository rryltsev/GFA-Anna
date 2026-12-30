"""Evidence and exclusions for the transition metal search, no regression to impute sizes."""
from pathlib import Path as P
import hashlib,html,json,csv,re
import pandas as pd
import pymupdf
p=P(__file__).resolve().parent
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def wjson(n,obj):(p/n).write_text(json.dumps(obj,ensure_ascii=False,indent=1),encoding='utf-8')
b=set((p/'excluded.txt').read_text().splitlines())
reserved=set(pd.read_csv(p.parent/'light/excluded.csv').system)
d=pd.concat([pd.read_csv(p/f) for f in ('train_data2.csv','test_data2.csv')],ignore_index=True)
assert len(d)==990 and d.Dmax.gt(0).all()
a=d.drop(columns=['index','Dmax'])
assert a.ge(0).all().all()
d=d.loc[(a>0).sum(axis=1)==3].copy()
assert len(d)==207
d['system']=a.loc[d.index].apply(lambda v:'-'.join(sorted(v[v>0].index)),axis=1)
q=d.groupby('system').Dmax.agg(['size','min','max']).reset_index()
q['blocked']=q.system.isin(b);q['already_screened']=q.system.isin(reserved)
q.to_csv(p/'DPN_summary.csv',index=False)
z=q[~q.blocked];print('Ternaries',len(q),len(d),'survive',len(z),'not seen',(~z.already_screened).sum())
assert z['size'].max()==1 and len(z)==8
link='https://doi.org/10.3390/met5042134'
def formula(x):return f'Cu{(100-x)/2:g}Zr{(100-x)/2:g}Zn{x:g}'
rows=[[formula(x),2,'crystals in rod','2 mm is a tested diameter',link,'pp. 2136–2139, Figs. 1–3',False] for x in [1.5,2.5,4.5,7,10,14]]
rows[-1][2]='bottom amorphous by OM, middle and top crystalline by XRD'
wp=p/'wu15.pdf'
z=pymupdf.open(wp)
assert len(z)==14
blocks=[]
for i,ty,note in [(3,'method','Injection cast rods, fixed diameter 2 mm. Six ternary compositions plus one binary control. XRD and optical microscopy.'),
 (4,'figure','Figure 1. Diffraction detects crystals. Low Zn alloys show martensitic signatures. B2 becomes important at 4.5 and 7 at.% Zn.'),
 (5,'figure','Figure 2. Cu43Zr43Zn14 looks glassy at the bottom only. The text reports mixed phases in the middle and at the top.'),
 (6,'caption','Figure 2 confirms the fixed diameter. Figure 3 compares the top and bottom of the rod at 2.5 at.% Zn.')]:
 asset=f'wu15_p{i}.jpg'
 assert (p/asset).is_file()
 blocks.append(dict(id=f'wu15-p{i}',page=i,order=1,type=ty,content=note,asset=asset,print_page=2133+i))
(p/'blocks.jsonl').write_text(''.join(json.dumps(v,ensure_ascii=False)+'\n' for v in blocks),encoding='utf8')
(p/'document.md').write_text('# Wu et al. · Cu–Zr–Zn\n\n[Original paper]('+link+'). Focused evidence notes, pages 2136–2139 only.\n\n'+'\n'.join(f"## {v['id']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})\n" for v in blocks),encoding='utf8')
wjson('extraction.json',dict(filename=wp.name,original_name='metals-05-02134.pdf',source=link,sha256=sha(wp),pages=len(z),requested=[3,4,5,6],reviewed=[3,4,5,6],method='builtin_vlm',reason='Local inspection of the relevant evidence only',files=['document.md','blocks.jsonl'],schema=list(blocks[0]),checks='Figure captions, composition and phase evidence compared to text. No gaps in requested range.'))
z.close()
cn=p/'CN1982495A.html'
s=' '.join(html.unescape(re.sub(r'<[^>]*>','',cn.read_text(encoding='utf8'))).split())
t=s[s.index('D(mm)'):];t=t[:t.index('注：1)')]
assert '本实验条件下的样品直径尺寸' in s
alloy=re.findall(r'\b(\d{1,2}) (Ni\d+Co\d+(?:Nb\d+)?(?:Ta\d+)?) (\d+) (\d+) (\d+) (\d+) ',t)
assert len(alloy)==26
for n,f,D,tg,tx,tm in alloy:
 if int(n)>=20:rows.append([f,D,'reported sample','sample diameter only','https://patents.google.com/patent/CN1982495A/zh',f'Table 1 row {n}, note 1',False])
pd.DataFrame(rows,columns=['formula','tested_diameter_mm','state','interpretation','source','locator','admitted']).to_csv(p/'withheld.csv',index=False)
print(len(rows),'fixed diameters')
wjson('screen.json',dict(protonet='https://github.com/YongChaoLiang/Dmax-ProtoNet/tree/main/dataset',
 source='https://doi.org/10.1088/1402-4896/ae8ac8',original=len(a),synthetic_used=0,ternary_rows=len(d),ternary_systems=len(q),passing_chemistry=len(q[~q.blocked]),passing_new=len(q[~q.already_screened]),passing_five=0,
 first_queries=len(list(p.glob('oa??.json'))),first_unique=len(pd.read_csv(p/'catalog.csv')),further_search='34 extra OpenAlex requests returned HTTP 429. No data inferred.',
 downloads={n:sha(p/n) for n in ['train_data2.csv','test_data2.csv','CN1982495A.html','wu15.pdf']}))

