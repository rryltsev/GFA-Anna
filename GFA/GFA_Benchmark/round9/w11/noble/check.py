"""Offline reconstruction w11. Keep all output in this folder. Run using local .venv python -B."""
import sys
sys.dont_write_bytecode=True
from fraction_scan import *
sys.path.insert(0,str(base/'local_lib'))
from light_tools import fitz,img
import sources
probe()
strict={r['Система']for r in rows(base/'round8/Dmax_строго.csv',';')}
combined={r['system']for r in rows(base/'round8/light/excluded.csv')}
assert len(masked)==762 and len(strict)==9 and combined==masked|strict|{'Ag-P-Pt'} and len(combined)==772
archives=[base/'round8/Резерв.csv',P('../../Резерв_01.csv')]+[P('../../w%02d/Резерв_%02d.csv'%(i,i))for i in range(2,11)]
prior=[r for f in archives for r in rows(f,';')]
def norm(formula):
 v=decode(formula)
 assert len(v)==3 and abs(sum(x[1]for x in v)-100)<.05,(formula,v)
 return tuple(sorted(v))
old_keys={norm(r['Состав, ат.%']) for r in prior}
old_systems={r['Система']for r in prior}
pt=[
 (4,'Pt76P20B4',.957),
 (5,'Pt80P12.5Si7.5',.963),
 (6,'Pt75Si20B5',.960),
 (7,'Pt71Cu6Si23',.931),
 (8,'Pt71Ni6Si23',.933),
 (9,'Pt71Co6Si23',.937),
 (11,'Pt75Cr5P20',.943),
 (12,'Pt65Ni9B26',.940)]
scan=rows('fraction_scan.csv')
patt=rows('minima.csv')
def pat(name,num):
 return next(r for r in scan if r['pub']==name and r['text'].startswith(str(num)+' | '))
def url(n):return obj(n+'.pdf.meta.json')['source']
mw=dict(Pt=195.084,Si=28.085,Cu=63.546,Ni=58.6934,Co=58.933194,B=10.81,P=30.973762,Cr=51.9961)
comp=[];new=[]
for no,form,w in pt:
 a=pat("US8361250B2",no)
 b=pat("US20100230012A1",no)
 c=pat("US9119447B2",no)
 d=pat("US20130139931A1",no)
 assert form==a['formula']==b['formula'] and a['scale']=='per1' and c['formula']==d['formula']
 assert (a['formula']!=c['formula'])==(no==9)
 assert a['text'].endswith('<0.5') and c['text'].endswith('<0.5')
 assert float(a['text'].split('|')[2])==w
 at=norm(form)
 calc=dict(at)['Pt']*mw['Pt']/sum(mw[e]*v for e,v in at)
 assert (round(calc,3)!=w)==(no==9)
 comp.append([no,form,a['system'],a['text'].split('|')[1].strip(),'<0.5','%.3f'%w,round(calc,6),round(w-calc,6),b['formula'],c['formula'],d['formula'],int(no==9)])
 note='Предел критического диаметра полностью аморфного стержня. Флюс B₂O₃, впрыск Ar 1,5 атм, кварцевый капилляр со стенкой около 10% внутреннего диаметра, водяная закалка. Проверка аморфности по XRD без кристаллических пиков и/или по ДСК. Для контрольных составов отдельных кривых нет.'
 if no==9:note+=' Номинал спорен. В US20100230012A1, US8361250B2 и EP2396435B1 указан Co, в продолжении US20130139931A1 и US9119447B2 указан Cu. Опубликованная массовая доля Pt 0,937 не согласуется с обеими версиями.'
 new.append([a['system'],form,'bound','<0.5',url('US8361250B2')+'#page=8',f'US8361250B2, PDF 8 col. 7, Table 2, Comparative Example {no}. Protocol PDF 7 col. 6 lines 10–67. Definition PDF 8 col. 8 lines 31–43.',note,'Demetriou_US8361250_quartz_capillary_water','US8361250B2_8.png',''])
write('pt_comparison.csv','example,formula,system,printed_fraction,Dmm,wPt_table,wPt_calculated,table_minus_calc,US20100230012A1,US9119447B2,US20130139931A1,flag',comp)
assert any(x['pub']=='EP1548143B1'and x['text']=='Example 16 | Cu55Hf40Ga5 | 784 | 847 | 63 | 0.58 | 100' for x in scan)
with fitz.open('EP1548143B1.pdf')as doc:
 assert 'Cu55Hf40Ga5' in doc[4].get_text()
 assert 'a diameter of 1 mm' in doc[3].get_text() and 'a diameter of 1 mm' in doc[5].get_text()
new.append(['Cu-Ga-Hf','Cu55Hf40Ga5','bound','>=1',url('EP1548143B1')+'#page=5','EP1548143B1, PDF 5 Table 1 Example 16, PDF 4 §§0026–0027, PDF 6 §0029.','Дуговая плавка, литьё стержня 1 мм в форму. Авторы указывают XRD и оценку аморфной доли по теплоте кристаллизации относительно аморфной ленты 20 мкм. Для №16 в таблице 100%. Tg 784 K и Tx 847 K измерены на ленте. Более крупный предел не установлен.','EP1548143_mold_cast_XRD_DSC','EP1548143B1_5.png',''])
assert len({norm(x[1]) for x in new})==len(new)==9
pl={r['system']for r in rows('../../catalog/leads.csv')}|{r['system']for r in rows('../../w04/pd/meltspin.csv')}
for system,form,*rest in new:
 assert '-'.join(k for k,v in norm(form))==system
 assert system not in (combined|old_systems|pl) and norm(form) not in old_keys
 assert P(rest[-2]).is_file()
assert 'Cu-P-Pt' in masked and 'Ag-P-Pt' in old_systems and 'Co-Pd-Si'in old_systems
header=P('../../w10/maps/reserve.csv').read_text(encoding='utf-8-sig').splitlines()[0]
assert header=='system,formula,kind,Dmm,url,locator,note,protocol,asset,earlier_proxy'
write('reserve.csv',header,new)
systems=sorted({x[0]for x in new}|set('Ag-P-Pt Co-Pd-Si Cu-P-Pt Al-Co-Lu B-Ni-Si Cr-Ni-P Al-Cu-Zr Co-Cu-Zr Au-Cu-Y Au-Ge-Si Ag-Cu-Pd Ag-Cu-Pt B-Cu-Pt P-Pd-Pt Ni-P-Si'.split()))
write('eligibility.csv','system,mask762,strict9,mask772,prior_reserve,prior_formulas,proxy_catalog,added_bounds',(
 [k,int(k in masked),int(k in strict),int(k in combined),int(k in old_systems),' '.join(r['Состав, ат.%']for r in prior if r['Система']==k),int(k in pl),sum(x[0]==k for x in new)]for k in systems))
# Control data from a masked family, never entered in the reserve. Na et al., PNAS 2020.
table1={14:('1.5–2*',504,828.9,879.4,1,67.7),16:(3,504,827.8,877.5,1,68.7),18:(4,505,816.9,864.1,.5,71.8),20:('6–7',505,825.6,833.7,1,67.8),23:(15,505,823.8,827.9,.2,68.5),27:(27,506,819.5,840.1,.1,67.5)}
with fitz.open('CalPNAS20_SI.pdf')as doc:g=doc[2].get_drawings()
ref=g[0]['rect']
coords=[]
for i,(x,y)in enumerate([(14,2),(16,3),(18,4),(20,6.5),(21.5,10),(23,15),(25,25),(27,27)]):
 circle=g[122+2*i]
 assert circle['fill']==((0.,0.,1.)if i!=7 else(1.,0.,0.))
 rc=circle['rect'];e=g[97+3*i]['rect']
 px=(rc.x0+rc.x1)/2;py=(rc.y0+rc.y1)/2
 xc=10+20*(px-ref.x0)/ref.width;yc=30*(ref.y1-py)/ref.height
 err=15*e.height/ref.height
 assert abs(x-xc)<.002 and abs(y-yc)<.002 and abs(err-.1*y)<.002
 coords.append(['Pt%gCu%gP20'%(80-x,x),x,y,round(err,3),round(px,4),round(py,4),round(xc,5),round(yc,5),*table1.get(x,['']*6),1,'10.1073/pnas.1916371117',url('CalPNAS20_SI')+'#page=3',url('CalPNAS20')+'#page=3'])
write('masked_CuPPt.csv','formula,Cu_at,FigS2_Dmm,FigS2_error_mm,x_pt,y_pt,x_from_vector,D_from_vector_mm,T1_Dmm,Tg10_K,Ts_K,Tl_K,heating_K_min,heat_of_fusion_J_g,mask762,doi,FigS2,Table1',coords)

# DOI coverage compared to the earlier curated snapshots, not a claim of new publications.
snapshots=['../../w08/cross/papers.csv','../../w04/pd/bibliography.csv','../../w04/gold/citing.csv','../../w10/rods/index.csv','../../w06/minor/index.csv']
seen={z['doi'].strip().lower() for f in snapshots for z in rows(f) if z.get('doi','').strip()}
catalog={};coverage=[]
for path in sorted(P().glob('d_*.json'))+sorted(P().glob('s_*.json')):
 if '.meta.' in path.name:continue
 result=obj(path)
 dc=path.name.startswith('d_')
 coverage.append([path.name,result['meta']['total'] if dc else result['total'],len(result['data'])])
 for x in result['data']:
  if dc:
   z=x['attributes']
   ref=('DataCite',x['id'])
   entry=[x['id'],z.get('publicationYear'),z['titles'][0]['title'],z.get('url')]
  else:
   ref=('SemanticScholar',x['paperId'])
   entry=[(x.get('externalIds') or {}).get('DOI',''),x.get('year'),x['title'],'https://www.semanticscholar.org/paper/'+x['paperId']]
  catalog.setdefault(ref,[entry,[]])[1].append(path.name)
write('index.csv','database,key,doi,year,title,url,queries,doi_in_5_previous_indices',([*k,*v,' '.join(q),int(v[0].lower()in seen)if v[0]else'']for k,(v,q)in catalog.items()))
write('coverage.csv','file,advertised_total,returned',coverage)
assert len(coverage)==15 and sum(x[0].startswith('d_')for x in coverage)==5
assert sum(k[0]=='DataCite' for k in catalog)==206
assert sum(k[0]=='SemanticScholar' for k in catalog)==1032
assert len(old_keys)==len(prior)
assert all(len(rows(p))>0 for p in snapshots)
assert len([r for r in prior if r['Система']=='Ag-P-Pt'and r['Численный Dmax, мм']])==4
# Group by system and family/protocol. A limit is never recoded as an observed diameter.
sizes=Counter((r['system'],r['protocol'])for r in rows('reserve.csv'))
assert set(sizes.values())=={1}
assert all(r['kind']=='bound'for r in rows('reserve.csv'))
assert len({r['pub']for r in patt})==527
assert {r['family']for r in scan if r['scale']=='per1'}=={'42562085','63038727'}
assert len(rows('masked_CuPPt.csv'))==8
for file in ('US8361250B2','US20100230012A1','US9119447B2','EP2396435B1','EP1548143B1','CalPNAS20_SI','dmUS20130048152','dmUS9863024','d2US20160076137','d3US20170088933'):
 assert P(file+'.pdf').read_bytes().rstrip().endswith(b'%%EOF'),file
if '--render' in sys.argv:
 from render import reproduce
 reproduce()
log=obj('search.json')
stats={'mask':len(masked),'strict9':len(strict),'combined':len(combined),'old_reserve_rows':len(prior),'old_reserve_formula_keys':len(old_keys),'added_bounds':len(new),'added_exact':0,'added_series':0,'masked_controls':len(coords),'patent_files':len(patt),'patent_publications':len({r['pub']for r in patt}),'hits_1_or_100_scale':len(scan),'naive_hits_1_scale':sum(r['scale']=='per1'for r in scan),'search_batches':len(log),'web_search_strings':sum(len(r['queries'])for r in log),'dc_records':sum(x[2]for x in coverage if x[0].startswith('d_')),'s2_records':sum(x[2]for x in coverage if x[0].startswith('s_')),'dc_keys':sum(k[0]=='DataCite' for k in catalog),'s2_keys':sum(k[0]=='SemanticScholar' for k in catalog),'doi_not_in_five_snapshots':len({v[0].lower()for v,q in catalog.values()if v[0]}-seen)}
if P('notes.md').is_file():
 for path in re.findall(r'\]\(([^)]+)\)',P('notes.md').read_text(encoding='utf8')):
  if not path.startswith('http'):assert P(path).is_file(),path
print(json.dumps(stats))
P('audit.json').write_text(json.dumps(stats,indent=1)+'\n',encoding='utf8')

# Article-level outcomes for offline provenance. More detailed reasons in notes.md.
outcome=[
 ('US8361250B2','8, col.7 Table 2','reserve','8 upper limits, one disputed nominal, method col.6 and definition col.8'),
 ('US20100230012A1','8, Table 2','same_data','Example 9 Co'),
 ('US9119447B2','8, Table 2','same_data','Example 9 Cu, as in example 7'),
 ('EP2396435B1','6, Table 2','same_data','Example 9 Co, row 8 typographic i in Pt index'),
 ('CN102317482B','9, Table 2','same_data','Example 9 Co'),
 ('KR20110115605A','13, Table 2','same_data','Example 9 Co'),
 ('JP6089400B2','11, Table 2','same_data','Example 9 Co'),
 ('EP1548143B1','4-6, Table 1 Example 16','reserve','Cu55Hf40Ga5 >=1'),
 ('CalCoNiCu','2, Fig. 2d Table I','mask','Pt60Cu20P20 <4 mm'),
 ('CalPNAS20','3, Table 1','mask','Pt80-xCuxP20, 6 nominal formulas, 2 intervals'),
 ('CalPNAS20_SI','3, Fig. S2','mask','Pt80-xCuxP20, 8 graph points including those in Table 1'),
 ('CalPNAS14','main text','multicomponent','Ni-Cr-Nb-P-B'),
 ('CalPNAS14_SI','1, sample preparation','multicomponent','Ni-Cr-Nb-P-B'),
 ('CalWeiner','3,6','foil','Pd80-xCoxSi20 piston and anvil'),
 ('CalHasegawa','11','foil','MxPd80-xSi20 piston and anvil'),
 ('CalMarzwell','13-14','foil','2 mm rods were intermediates, glass made as foil'),
 ('CalXLiu','59, Table 3.4','multicomponent','Fe-Co-Si-B-P'),
 ('CalFloyd','69, Tables 2.1-3','multicomponent','Fe-Co-Si-B-P'),
 ('CalHoff','45, Fig. 2.1 and 86, Fig. 4.1','multicomponent_or_mask','Ni-Cr-Nb-P-B Dmax and Pt-Cu-P nucleation'),
 ('CalKalten','27','multicomponent','Pd43Ni10Cu27P20 parts'),
 ('SFS2007','4,7','thickness','18K Au and 850Pt alloys'),
 ('SFS2013','5,8','thickness','2 mm plate, ternary plot for hardness'),
 ('dmUS10006112','11, Table 1','multicomponent','Al contamination on five-element base'),
 ('dmUS20150050181','10-11, Tables','same_data','Al contamination'),
 ('dmUS20130048152','67-69, 74-75','multicomponent','Ni-Cr-Nb-P-B plus variable additions'),
 ('dmUS9863024','18, Table 1','multicomponent','Ni-Cr-Nb-P-B and Si'),
 ('dmUS20150159240','13, Table 1','multicomponent','Ni-Cr-Nb-P-B recycling'),
 ('d2US20160076137','21-23, Tables 2-3','mask','Al-Cu-Zr and Co-Cu-Zr, plates and rods'),
 ('d3US20170088933','47-48, Tables 5-7','other','XPS depth, ion release')]
assert {a+'.pdf'for a,*_ in outcome}=={f.name for f in P().glob('*.pdf')}
write('status.csv','asset,pdf_locator,decision,detail,url',([a+'.pdf',b,c,d,url(a)] for a,b,c,d in outcome))
