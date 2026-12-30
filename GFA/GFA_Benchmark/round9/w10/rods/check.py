"""w10/rods, offline audit. Do not touch any common outputs."""
import os,sys,csv,json,hashlib,re,math
from pathlib import Path as P
from statistics import linear_regression
here=P(__file__).resolve().parent
os.chdir(here)
base=here.parents[2]
sys.path.insert(0,str(base/'local_lib'))
sys.dont_write_bytecode=True
import sources
import hold
def rows(f,sep=','):
    with f.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp,delimiter=sep))
def write(name,header,seq):
    with open(name,'w',encoding='utf-8-sig',newline='') as fp:
        out=csv.writer(fp)
        out.writerow(header.split(','))
        out.writerows(seq)
def obj(name):return json.loads(P(name).read_bytes())
mask=set((base/'round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
mask2={r['system'] for r in rows(base/'round8/light/excluded.csv')}
strict={r['Система'] for r in rows(base/'round8/Dmax_строго.csv',';')}
assert len(mask)==762 and len(mask2)==772 and len(strict)==9
assert mask2==mask|strict|{'Ag-P-Pt'}
assert mask2==set(obj('../../w03/transition/blocked.json'))
archives=[base/'round8/Резерв.csv',P('../../Резерв_01.csv')]+[P('../../w%02d/Резерв_%02d.csv'%(i,i)) for i in range(2,10)]
prior=[r for name in archives for r in rows(name,';')]
used={r['Система'] for r in prior}
assert len(prior)==92
assert {'Mg-Ni-Si','B-Nd-Ni','B-Ni-Pr','Hf-Nb-Ni'}.isdisjoint(mask2|used)
assert 'Gd-Mg-Ni' not in strict
systems='Nb-Ni-Sb Ag-Nb-Ni Ni-P-Ta B-Nd-Ni B-Ni-Pr Mg-Ni-Si Gd-Mg-Ni Al-Ce-Ni Ce-Ga-Ni Cr-Ni-Si Ni-Ti-Zr Al-Cu-Zr Fe-P-Pd Hf-Nb-Ni Nb-Ni-Ti B-Ni-W Mo-Nb-Ni Nb-Ni-S'.split()
write('eligibility.csv','system,in762,in772,strict9,prior_reserve,prior_formulas',(
    [e,int(e in mask),int(e in mask2),int(e in strict),int(e in used),' '.join(sorted({r['Состав, ат.%'] for r in prior if r['Система']==e}))] for e in systems))
header=P('../../w09/ferro/reserve.csv').read_text(encoding='utf-8-sig').splitlines()[0]
assert header=='system,formula,kind,Dmm,url,locator,note,protocol,asset,earlier_proxy'
if not P('reserve.csv').exists():write('reserve.csv',header,[])
assert P('reserve.csv').read_text(encoding='utf-8-sig').splitlines()==[header]
# Discovery metadata. Keys are per index, not new papers. For S2 total is an estimate.
catalog={}
coverage=[]
for path in sorted(P().glob('dmetal?.json'))+sorted(P().glob('smap*.json')):
    if '.meta.' in path.name:continue
    result=obj(path)
    dc=path.name.startswith('dmetal')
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
write('index.csv','database,key,doi,year,title,url,queries',([*k,*v,' '.join(q)] for k,(v,q) in catalog.items()))
write('coverage.csv','file,advertised_total,returned',coverage)
assert len(coverage)==16
assert sum(z[2] for z in coverage if z[0].startswith('smap'))==933
assert sum(z[2] for z in coverage if z[0].startswith('dmetal'))==221
# Two identical PDF copies served via Chinese/English pages.
assert P('HPL_5865_zh.pdf').read_bytes()==P('HPL_5865_en.pdf').read_bytes()
assert obj('HPL_crossref.json')['message']['DOI'].lower()=='10.3788/hplpb20122401.0229'
assert '纯镨金属粉' in __import__('pymupdf').open('HPL_5865_zh.pdf')[0].get_text()
assert len(obj('OA_MgNiSi.json')['abstract_inverted_index'])==1
assert 'Mg75Ni15Si10' in next(iter(obj('OA_MgNiSi.json')['abstract_inverted_index']))
r1,r2=obj('zen15577072.json'),obj('zen15631688.json')
assert r1['conceptdoi']==r2['conceptdoi']=='10.5281/zenodo.15577071'
assert r2['files'][0]['key']=='Jalcom_MH_Hardness.rar'
assert r1['files'][0]['checksum']=='md5:'+hashlib.md5(P('JALCOM.zip').read_bytes()).hexdigest()
# Fig 4 two endpoint samples, panels a,b. Confirm Fig 5b axis meaning by direct slope.
hv=[]
for x,dx,label in [(0,[12.86,18.94,29.46,43.62],1.69),(15,[12.54,18.16,26.32,38.36],1.86)]:
    loadg=[25,50,100,200]
    slope,offset=linear_regression([math.log10(d/1000) for d in dx],[math.log10(p/1000) for p in loadg])
    assert round(slope,2)==label
    for d,p in zip(dx,loadg):
        hv.append([x,p,d,round(math.log10(d/1000),6),round(math.log10(p/1000),6),round(1.8544*p*1000/d**2,3),round(slope,5),label])
write('indentation.csv','x,force_g,diagonal_um,log_d_mm,log_P_kg,HV_from_fig4,Meyer_slope_fit,Meyer_slope_fig5b',hv)
if '--render' in sys.argv:
    from light_tools import img,fitz
    img('KoreanNi.pdf',[6,7],.49)
    img('USNi23.pdf',[7],.4)
    img('Thai.pdf',[2],1.15)
    img('Thai.pdf',[3],1.2)
    img('Cal8084.pdf',[11,12,14],1.14)
    img('Cal2158.pdf',[46,47,48,92],1.12)
    img('Cal2158.pdf',[58],1.2)
    img('HPL_5865_zh.pdf',range(1,6),1.65)
    with fitz.open('HPL_5865_zh.pdf') as d:
     for file,n,rc,z in [('GaoMethod',0,(6,648,508,728),3.1),('GaoXRD',1,(59,330,452,498),4.2),('GaoDTA',2,(299,25,493,194),5.2)]:
      d[n].get_pixmap(matrix=fitz.Matrix(z,z),clip=fitz.Rect(rc)).save(file+'.png')
    from zipfile import ZipFile
    from PIL import Image
    from io import BytesIO
    with ZipFile('JALCOM.zip') as z:
     for x in sorted(z.infolist(),key=lambda t:t.filename):
      assert x.file_size<80000000
      im=Image.open(BytesIO(z.read(x)));print(x.filename,im.size)
      im.thumbnail((560,450));im.convert('RGB').save('Singh'+x.filename[4]+'.png')
log=obj('search.json')
assert len(log)==105 and sum(len(z['queries'])for z in log)==311
for path in re.findall(r'\]\(([^)]+)\)',P('notes.md').read_text(encoding='utf8')):
    if not path.startswith('http'):
        assert P(path).is_file(),path
raw=rows(P('Gao_xrd.csv'))
assert len(raw)==6 and len(set(z['sample_id']for z in raw))==6
assert all(z['diameter_mm']=='6' and z['formula_verified']==z['critical_size_verified']=='0' for z in raw)
assert [z['sample_id']for z in raw if z['structure']=='fully amorphous']==['Nd-1-1']
assert len(rows(P('hold.csv')))==3
stats={'old_mask':len(mask),'old_plus_main_and_AgPPt':len(mask2),'previous_reserve_rows':len(prior),'unique_systems_mask_plus_reserve':len(mask2|used),'DataCite_keys':sum(k[0]=='DataCite' for k in catalog),'S2_keys':sum(k[0]=='SemanticScholar' for k in catalog),'search_batches':len(log),'queries':sum(len(r['queries']) for r in log),'new_series':0,'reserve_rows':len(rows(P('reserve.csv')))}
print(json.dumps(stats))
P('audit.json').write_text(json.dumps(stats,indent=1)+'\n',encoding='utf8')
