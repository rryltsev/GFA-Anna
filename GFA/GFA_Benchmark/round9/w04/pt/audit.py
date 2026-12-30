"""Cross-check priority/publication pairs and record selected PDF evidence."""
from round9.w04.pt.network import D,sha,load,write
import json,csv,re
from pathlib import Path
from collections import Counter
def rd(n,sep=','):
 with (D/n).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=sep))
def put(n,value):
 (D/n).write_text(json.dumps(value,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
def visuals():
 evidence=[('dcw.pdf','dcw.pdf',100,96,'section','§7.2. Mg3Pd5, metastabile Phase vom Ge3Rh5-Typ. Nach 10 h, 15 zusätzliche Reflexe. Abb. 7.3, Dreiphasenverfeinerung.'),
 ('gi24.pdf','1450-53392400009G.pdf',8,112,'tables','Tables 3 and 4. Pd fractions for Mg306Pd77 and Mg785Pd215 are 0.201 and 0.215 in the thermodynamic model. Mg3Pd5 is absent from Table 3.'),
 ('gi24.pdf','1450-53392400009G.pdf',9,113,'figure','Fig. 6. Binary Mg–Pd, mole fraction of Pd, temperature in K. A calculated diagram compared with experimental points. No ternary section.')]
 downloads={r['file']:r for r in map(json.loads,load(D/'access.jsonl').splitlines())if r.get('code')==200}
 for n,z in downloads.items():assert z['sha256']==sha(D/n)
 docs={};parts=[]
 for file,original,pn,printed,typ,note in evidence:
  id=Path(file).stem+'_'+str(pn)
  asset=id+'.png'
  if file not in docs:docs[file]=dict(filename=file,original=original,url=downloads[file]['url'],sha256=sha(D/file),method='builtin_vlm',scope='Selected pages only',requested=[],reviewed=[],gaps=[])
  docs[file]['requested'].append(pn);docs[file]['reviewed'].append(pn)
  parts.append(dict(id=id,document=file,page=pn,print_page=printed,order=1,type=typ,content=note,asset=asset,asset_sha256=sha(D/asset)))
 src='../../../expansion/noble/US10161018.pdf'
 docs[src]=dict(filename=src,original='US10161018.pdf',url='https://patentimages.storage.googleapis.com/fb/0a/97/8fc90482eb212e/US10161018.pdf',sha256=sha(D/src),method='builtin_vlm',scope='Table 7 and adjacent text',requested=[39],reviewed=[39],gaps=[])
 parts.append(dict(id='ex27',document=src,page=39,print_page='col. 20',order=1,type='table',content='Table 7. Example 27, Pt63.5Pd13.5P23, 85.2 wt.% Pt, critical rod diameter <0.5 mm. Example 12 is the end member with Ag instead of Pd.',asset='ex27.png',asset_sha256=sha(D/'ex27.png')))
 put('extraction.json',dict(documents=list(docs.values()),schema=list(parts[0])))
 (D/'blocks.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n'for x in parts),encoding='utf8')
 (D/'document.md').write_text('# Mg–Pd and P–Pd–Pt. Selected primary evidence\n\n'+'\n\n'.join(f"## {v['document']} · p. {v['print_page']}\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in parts)+'\n',encoding='utf8')
def validate():
 pages=rd('pages.csv');pubs={k['patent']:k for k in pages}
 assert len(pubs)==len(pages)==369
 assert all(sha(Path(x['path']))==x['sha256']for x in pages)
 assert sum(r['path'].startswith('round9/w04/pt/')for r in pages)==42
 groups=rd('groups.csv');ag=rd('agppt.csv')
 agset={'US10161018B2','US20160340758A1'}
 assert {u['patent']for u in ag if u['relation']=='pubs'}==agset
 assert {u['patent']for u in ag if u['relation'].startswith('forward')}=={'US10895004B2','US10801093B2','CN109338147A'}
 assert {u['family']for u in pages if u['patent']in agset}=={'57325310'}
 actual=rd('tables.csv');previous=rd('../../../round8/precious/PtAgP.tsv','\t')
 assert len(previous)==6
 S={z['formula']:z['Dmm'] for z in previous}
 assert {r['publication']for r in rd('silver.csv')}==agset
 assert all(len([r for r in actual if r['publication']==x and r['table']=='7' and r['locator']=='27 Pt63.5Pd13.5P23 85.2 <0.5'])==1 for x in agset)
 ties=0
 records=[]
 for x in sorted(agset):
  rows=[r for r in actual if r['publication']==x and r['system']=='Ag-P-Pt']
  assert len(rows)==14 and set(r['formula']for r in rows)==set(S)
  for r in rows:
   i=int(r['table']);tokens=r['locator'].split()
   p0=next(v for v in previous if v['example']==tokens[0])
   assert p0['formula']==r['formula']
   if i in (3,5,7):assert tokens[-1]==p0['Dmm']
   if i in (4,6,8):assert all(abs(float(p0[j])-float(tokens[k]))<1e-8 for j,k in [('Tg_C',2),('Tx_C',3),('Ts_C',5),('Tl_C',6)])
   records.append([x,i,r['row'],tokens[0],tokens[1],p0['Dmm'] if i in (3,5,7)else '',int(i!=3)])
 write('checked.csv','publication table html_row example formula rod_mm repeated_or_thermal',records)
 vals=[float(v) for v in S.values()if not v.startswith('<')]
 assert sum(x<y for x in vals for y in vals)==3 and len(vals)==4
 t=rd('sulfur.csv');assert len(t)==428
 assert Counter(x['ternary']for x in t if x['ternary'])=={'Nb-Ni-S':17,'Ni-Pd-S':20,'Ni-S-Ti':13,'Pd-S-Ti':5}
 assert set(range(1,429))-set(int(r['number'])for r in t)=={424}
 assert sum(r['number']=='423'for r in t)==2
 candidates=[z for z in groups if z['blocked']=='0'and int(z['distinct'])>=5]
 systems=set((z['family'],z['system'])for z in candidates)
 assert len(systems)==8
 fam=Counter(z['family']for z in pages)
 print('linked pages, with description, distinct family IDs, candidate page-groups, candidate family-groups',len(pubs),sum(int(x['characters'])>0 for x in rd('screen.csv')),len(fam)-int(''in fam),len(candidates),len(systems))
 print('Ag-P-Pt: 28 row matches, 6 different formulas, 4 numeric, 2 upper limits, 3 pairs')
if __name__=='__main__':validate();visuals()
