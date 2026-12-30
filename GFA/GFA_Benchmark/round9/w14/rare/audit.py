"""After the dated first reading, compare to R8, retain method caveats, then inspect the W12 sources.
No training. Read-only by default. Use --save to regenerate comparison tables only in this folder.
"""
from read import *
from decimal import Decimal
from itertools import combinations
import zipfile,xml.etree.ElementTree as ET
import openpyxl
R8=base/'round8';W12=base/'round9/w12';D=W12/'supp'
names=['2247_mmc1.docx','2299_mmc1.docx','4691_mmc1.xlsx','4445_A.xlsx','4703_mmc2.xlsx','6736aws.docx','6736g.docx','6736aws.xlsx','6736g.xlsx']
systems={'Ce-Cu-Ga','Al-Co-Ho','Al-C-La'}
def savecheck(name,header,data):
 b=io.StringIO(newline='')
 w=csv.writer(b);w.writerow(header.split(','));w.writerows(data)
 blob=b.getvalue().encode('utf-8-sig')
 if '--save'in sys.argv:P(name).write_bytes(blob)
 else:assert P(name).read_bytes()==blob,name
def formula(s):
 parts=re.findall(r'([A-Z][a-z]?)([\d.]+)',s)
 assert len(dict(parts))==len(parts)==3 and ''.join(k+x for k,x in parts)==s
 comp={k:Decimal(v)for k,v in parts}
 assert sum(comp.values())==100 and min(comp.values())>0
 return comp
def keyed(table,key):
 ix={r[key]:r for r in table}
 assert len(ix)==len(table)
 return ix
def control():
 recompute()
 assert digest('readings.csv')=='b1c2cdad114ff35ca5d397b25670f8782fe27356fe72c3c7f6ea5eeb6f24c155'
 for k in ('Ho','La','La2','Ce1','Ce2','Ce3'):
  r=keyed(rows('assets.csv'),'source_id')[k];assert digest(base/r['original_path_GFA_Benchmark'])==r['sha256']
 lock=W12/'lock_Dmax.json'
 assert digest(lock)==lock.with_suffix('.sha256').read_text().strip()
 manifest=obj(R8/'manifest.json')
 for n in ['observations.csv','predictions.csv']:
  assert digest(R8/n)==manifest['sha256']['round8/'+n]
 for p in [R8/'observations.csv',W12/'Dmax_fixed.csv']:
  assert digest(p)==obj(lock)['sha256'][p.relative_to(base).as_posix()]
 by_formula=keyed(rows('readings.csv'),'formula')
 old=keyed([r for r in rows(R8/'observations.csv')if r['system']in systems],'formula')
 fixed=keyed([r for r in rows(W12/'Dmax_fixed.csv',';')if r['system']in systems],'obs_id')
 predictions=keyed(rows(R8/'predictions.csv'),'obs_id')
 assert set(by_formula)==set(old) and len(old)==len(fixed)==30
 out=[]
 for f,r in by_formula.items():
  k=formula(f);l=old[f];s=r['system'];i=l['obs_id'];a=fixed[i];p=predictions[i]
  assert a['formula']==p['formula']==f and '-'.join(sorted(k))==s==p['system']==a['system']==l['system']
  d=Decimal(r['Dmm'])
  assert all(Decimal(v)==d for v in [l['low'],l['high'],l['Dmm'],a['low'],p['low']])
  assert l['open_low']==l['open_high']=='0'
  assert a['units']==l['units']=='mm' and l['geometry']==a['geometry']=='rod'
  assert 'https://doi.org/'+a['originating_doi']==r['source']=='https://doi.org/'+l['originating_doi']=='https://doi.org/'+p['originating_doi']
  assert a['method']==l['method'] and a['location']==l['location']
  c=[k[e]/100 for e in sorted(k)]
  assert all(Decimal(x['x'+str(j+1)])==v for j,v in enumerate(c)for x in (a,l))
  if s=='Al-C-La':
   thermal=next(t for t in laT if t[0]==f)
   for value,col in zip(thermal[2:7],('Tg','Tx','Tm','Tl','delta_printed')):
    assert Decimal(l[col])==value
  out.append([s,f,i,d,l['Dmm'],a['low'],p['low'],l['method'],l['location'],r['locator']])
 savecheck('agreement.csv','system,formula,obs_id,read_mm,R8_mm,w12_mm,R8_prediction_label_mm,R8_method,R8_locator,new_locator',out)
 counts=[]
 for s in sorted(systems):
  a=[z for z in out if z[0]==s]
  for rule in ['all']+({'Al-Co-Ho':['methods_Ho55_65_only','without_Ho55Al25Co20'],
          'Ce-Cu-Ga':['without_Ce70Ga15Cu15','10mm_right_censored','XRD_success_lower_limits_only']}.get(s,[])):
   subset=[(f,int(d))for _,f,i,d,*t in a if not (rule.startswith('without_')and f==rule[8:])
           and (rule!='methods_Ho55_65_only'or 55<=formula(f)['Ho']<=65)]
   possible=list(combinations(subset,2))
   def comparable(pair):
    (f,d),(g,e)=sorted(pair,key=lambda v:v[1])
    if rule=='XRD_success_lower_limits_only':
     upper={'Ce70Ga4Cu26':4,'Ce70Ga8Cu22':14,'Ce70Ga15Cu15':3}.get(f,float('inf'))
     return upper<=e
    return d<e
   counts.append([s,rule,len(subset),len(possible),sum(map(comparable,possible)),sum(x==max(d for f,d in subset)for f,x in subset)if rule!='XRD_success_lower_limits_only'else ''])
 savecheck('pairs.csv','system,reading,n,possible_pairs,strict_pairs,highest_plotted_D_count',counts)
 return old
def cells(x):
 return [''.join(y.text or '' for y in el.findall('.//{*}t'))for el in x.findall('./{*}tc')]
def doc(file):
 with zipfile.ZipFile(file) as z:root=ET.fromstring(z.read('word/document.xml'))
 rows0=root.findall('.//{*}tbl')[0].findall('./{*}tr')
 paras=[''.join(y.text or ''for y in x.findall('.//{*}t')) for x in root.findall('./{*}body/{*}p')]
 return rows0,paras
def refs(src):
 t,ps=doc(src);c=[]
 for j in range(618,631):
  row=t[j-1];r=cells(row)
  last=row.findall('./{*}tc')[-1]
  marker=last.find('./{*}tcPr/{*}vMerge')
  assert marker is not None
  state=marker.get('{http://schemas.openxmlformats.org/wordprocessingml/2006/main}val','continue')
  assert state==('restart'if j in [618,630]else'continue')
  assert r[-1].strip('[]')==('29'if j==618 else'30'if j==630 else'')
  c.append([src.name,j,r[0],r[-1],state,29 if j<630 else 30])
 entry=next(p for p in ps if re.match(r'^\[?29\]?',p))
 assert all(q in entry for q in ['Zhao','Zhang','115107','2017'])
 doi=obj('Zhao_doi.json')['message']
 assert doi['DOI']=='10.1063/1.4996269'and doi['volume']=='122' and str(doi['article-number']) in entry
 assert [a['family']for a in doi['author']]==['Zhao','Zhang']
 assert doi['reference'][16]['DOI']==ce_doi
 return c
def raw_inputs():
 data={};merge=[]
 def add(src,sheet,j,values,names,detail):
  x={k:str(values[i])for k,i in names.items()}
  v=[x.get(k,'')for k in ('formula','Dmm','Tg','Tx','Tl')]
  key=str(src),sheet,str(j)
  assert key not in data
  data[key]=v+[detail]
 for name in names[:2]:
  key=name[:4];j=167 if key=='2247'else 244
  t,ps=doc(D/name)
  cols={'formula':0,'Dmm':1,'Tg':2,'Tx':3,'Tl':4}if key=='2247'else {'formula':0,'Dmm':3}
  add(key,'mmc1 T1',j,cells(t[j-1]),cols,'')
 for stem in ['6736aws','6736g']:
  merge+=refs(D/(stem+'.docx'))
  t,ps=doc(D/(stem+'.docx'))
  for j in range(618,623):
   add('6736',stem+' T1',j,cells(t[j-1]),{'formula':0,'Dmm':4,'Tg':1,'Tx':2,'Tl':3},'DOCX vMerge Ref 29 rows 618..629 = 10.1063/1.4996269')
 savecheck('word_merges.csv','asset,row,formula,ref_in_cell,vMerge,reference_resolved',merge)
 with zipfile.ZipFile(D/'4691_mmc1.xlsx')as z:
  tab=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
  groups={x.get('ref')for x in tab.findall('.//{*}mergeCell')}
  assert {'B39:B50','B1709:B1733'}<=groups
 for name in names[2:5]+names[7:]:
  b=openpyxl.load_workbook(D/name,data_only=True,read_only=True,keep_links=False)
  try:
   for s in b:
    key=name[:4]
    if key=='4703'and s.title not in ['Appendix A','Dataset S1','Dataset S2','Table S2']:continue
    if key!='4703'and s.title!=b.sheetnames[0]:continue
    for j,v in enumerate(s.values,1):
     if key=='4691':
      if j==39:assert v[1]=='10.1063/1.4996269'
      if j==1709:assert v[1]=='10.1016/j.commatsci.2021.110480'
      if j not in [39,40,41,42,43,1668,1727]:continue
      mark='XLSX B39:B50 = 10.1063/1.4996269'if j<44 else ('XLSX B1709:B1733 = 10.1016/j.commatsci.2021.110480'if j==1727 else v[1])
      add(key,'mmc1 '+s.title,j,v,{'formula':2,'Dmm':6,'Tg':3,'Tx':4,'Tl':5},mark)
     elif key=='6736':
      if j==1:assert v[-1]=='Y (Dmax)'
      if 619<=j<=623:add(key,name[:-5]+' '+s.title,j,v,{'formula':1,'Dmm':-1,'Tg':2,'Tx':3,'Tl':4},'numeric duplicate of DOCX, no direct reference in this sheet')
     elif key=='4445'and j==5673:
      add(key,'mmc1 '+s.title,j,v,{'formula':1,'Dmm':2},'')
     elif key=='4703'and j=={'Appendix A':390,'Dataset S1':355,'Dataset S2':168,'Table S2':390}[s.title]:
      cols={'formula':0,'Dmm':1,'Tg':2,'Tx':3,'Tl':4}if s.title=='Dataset S2'else{'formula':0,'Dmm':4,'Tg':1,'Tx':2,'Tl':3}
      add(key,'mmc2 '+s.title,j,v,cols,'Deng and Xiong'if s.title=='Table S2'else'')
  finally:b.close()
 return data
def secondary(old):
 records=raw_inputs()
 bysource={r['source']:r['doi']for r in rows(W12/'sources.csv')}
 out=[];groups=defaultdict(set)
 z=rows(W12/'secondary.csv')
 for v in z:
  if v['system']not in systems:continue
  f,d,g,x,l,ref=records.pop((v['source'],v['sheet'],v['row']))
  assert f==v['raw'] and Decimal(d)==Decimal(v['diameter']) and v['obs_id']==old[f]['obs_id']
  val=Decimal(old[f]['Dmm'])
  assert (val==Decimal(d))==(v['same_mm']=='True')
  match=''
  if f=='Ho55Al25Co20'and g:
   assert [Decimal(a)for a in (d,g,x,l)]==[3,649,707,1055]
   match='Li08 Table 2: D,Tg,Tx,Tl'
  if f=='La60Al30C10':
   assert [Decimal(a)for a in (d,g,x,l)]==[3,562,621,952]
   match='Zhang14 Table 1, both papers'
  if v['system']=='Ce-Cu-Ga':groups[f].add(tuple(Decimal(a)for a in (d,g,x,l)))
  out.append([v['system'],f,v['source'],bysource[v['source']],v['sheet'],v['row'],d,g,x,l,val,int(Decimal(d)==val),v['same_provenance'],ref,match])
 assert len(out)==34 and not records
 assert sum('Li08'in v[-1]for v in out)==6
 assert Counter(r[1]for r in out if not r[11])=={'Ce70Ga15Cu15':5,'Ho55Al25Co20':8}
 assert len(groups)==5 and all(len(v)==1 for v in groups.values())
 savecheck('sources_rechecked.csv','system,formula,source_code,doi_supplement,sheet_or_table,row,D_secondary,Tg,Tx,Tl,D_primary,same_mm,w12_provenance,reference_readback,numeric_correspondence',out)
 files=[D/n for n in names]+[W12/'secondary.csv',W12/'sources.csv',base/'round9/light/Li08.pdf',R8/'observations.csv',R8/'predictions.csv',W12/'Dmax_fixed.csv']
 savecheck('compared_inputs.csv','file_from_GFA_Benchmark,sha256',[[p.relative_to(base).as_posix(),digest(p)]for p in files])
 print('PASS 30 formulas and D in R8, W12, R8 prediction labels. 34 supplement cells: 21 agreement, 8 Ho and 5 Ce conflicts; 6 Ho points with three Li temperatures.')
if __name__=='__main__':secondary(control())
