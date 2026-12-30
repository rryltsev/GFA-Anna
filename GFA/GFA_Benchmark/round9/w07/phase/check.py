"""Offline provenance and coordinate checks for Ca-Mg-Pd. Writes only local audit CSV files."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from hashlib import md5,sha256
import csv, json, re
import pymupdf

d=Path(__file__).resolve().parent
base=d.parents[2]
sys='Ca-Mg-Pd'
def read(f): return (d/f).read_text('utf-8-sig')
def inp(f): return list(csv.DictReader(read(f).splitlines()))
def js(f): return json.loads(read(f))
def save(name,cols,rows):
    with (d/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(cols.split())
        w.writerows(rows)
def amounts(formula):
    pairs=re.findall(r'(Ca|Mg|Pd)([.\d]*)',formula)
    assert len(pairs)==len(dict(pairs)) and formula==''.join(k+v for k,v in pairs),formula
    return {k:F(v or '1') for k,v in pairs}
def x(formula):
    a=amounts(formula)
    return tuple(a.get(k,0)/sum(a.values()) for k in sys.split('-'))
def dist(a,b): return sum(abs(i-j) for i,j in zip(a,b))

# Match all rounded coordinates in the actual R7 model, not only formula strings.
m=js(base/'round7/structural/models.json')['core'][sys]
assert m['elements']==sys.split('-')
prior=dict(zip(m['phase_names'],m['phases']))
assert len(prior)==24 and all(p==[round(float(v),13) for v in x(f)] for f,p in prior.items())
reg={f:x(f) for f in prior}
for f in [base/'round4/phases/partial.csv',base/'round4/phases/structural.csv',base/'round6/phases/structural.csv',base/'round8/phase_points.csv',base/'round8/phase_search/amendments.csv',base/'round9/phase/amendments.csv',d/'../../w04/phase/scenarios.csv']:
    for row in inp(f):
        key=row.get('edge') or row['system']
        if set(key.split('-'))<=set(sys.split('-')):
            reg[row['formula']]=x(row['formula'])
checks=[]
for row in inp('scenarios.csv'):
    assert row['system']==sys
    r,f=row['replace_formula'],row['formula']
    assert r in prior
    closest=min(reg,key=lambda k:dist(x(f),reg[k]))
    dal=dist(x(f),reg[closest])*100
    assert dal>0 and closest==r
    checks.append([row['scenario'],r,f,*map(float,x(f)),len(reg),closest,float(dal),int(dal==0)])
save('comparison.csv','scenario replaced tested xCa xMg xPd n_prior closest L1_atpct exact_duplicate',checks)

loc=inp('locators.csv')
assert len(loc)==len({r['id'] for r in loc})==24
usage={r['scenario']:r['formula'] for fname in ('scenarios.csv','unconfirmed.csv') for r in inp(fname)}
extended=[]
for r in loc:
    assert (d/r['local']).is_file() and r['url'].startswith('https://'),r
    f=r['formula']
    if r['id'] in usage:assert usage.pop(r['id'])==f
    if not f: continue
    near=min(reg,key=lambda k:dist(x(f),reg[k]))
    dl=dist(x(f),reg[near])*100
    if r['replace_formula']:
        assert dl>0 and r['replace_formula'] in prior
        if near!=r['replace_formula']:
            assert f in ('Ca24Pd76','CaPd3.17') and near=='CaPd5',(f,near)
    else:
        assert dl==0
    extended.append([r['id'],f,*map(float,x(f)),near,float(dl),int(dl==0)])
assert not usage
save('all_checks.csv','id formula xCa xMg xPd nearest L1_atpct duplicate',extended)

# Derive co-ordinates from PDF vector paths, indexing by original zero-based MuPDF order.
pdf=base/'round4/phases/capd.pdf'
diagram=pymupdf.open(pdf)
paths=diagram[0].get_drawings()
def ends(i):
    assert len(paths[i]['items'])==1
    t,a,b=paths[i]['items'][0]
    assert t=='l'
    return a,b
a,b=ends(152)
c,e=ends(367)
assert a.x==c.x and b.x==e.x and a.y==b.y and c.y==e.y
def coord(pt):return (pt.x-a.x)/(b.x-a.x)*100, (a.y-pt.y)/(a.y-c.y)*1800
def point(i,j=1):return coord(ends(i)[j])
assert abs(point(1140)[0]-50)<.01 and abs(point(1143)[0]-200/3)<.03
assert ends(1144)[0]==ends(1180)[1]
assert round(point(1205)[0])==70 and round(point(1180)[0])==72
assert max(abs(point(i)[0]-100*float(x(f)[2])) for i,f in zip((1137,1138,1148,1139,1140,1143,1264),'Ca9Pd Ca3Pd Ca5Pd2 Ca3Pd2 CaPd CaPd2 CaPd5'.split()))<.15
v=[]
tags={152:'axis_atpct',367:'axis_top',1137:'Ca9Pd',1138:'Ca3Pd',1148:'Ca5Pd2',1139:'Ca3Pd2',1140:'CaPd',1143:'CaPd2',1144:'1090C',1264:'CaPd5'}
for i in [*tags,*range(1165,1206)]:
    for j,pt in enumerate(ends(i)):
        v.append([i,j,tags.get(i,'CaPd2_dashed'),round(pt.x,4),round(pt.y,4),*[round(n,5) for n in coord(pt)]])
save('capd_paths.csv','path_id end_id line pdf_x pdf_y axis_atpct_Pd axis_degC',v)
print('CaPd2 right edge 800 and 1090 C',point(1205),point(1180))

# Verify deposited compositions. Apply printed symmetry to fractional sites for conventional structures.
def trans(expr,pos):
    items=re.findall(r'[+-]?(?:[xyz]|\d+(?:/\d+)?)',expr)
    assert ''.join(items)==expr
    total=F()
    for t in items:
        key=t.strip('+-')
        total+=(-1 if t.startswith('-') else 1)*(pos[key] if key in pos else F(key))
    return total%1
sites=[]
def add(s,site,el,xyz,m,occ,z):
    sites.append([s,site,el,*xyz,m,float(occ),z,float(occ*m/z)])
    return occ*m/z
def parse_cif(f,formula,mod=False):
    text=read(f).replace('\r','')
    z=int(re.search('_cell_formula_units_Z\\s+(\\d+)',text)[1])
    if not mod:
        ops=text.split('_symmetry_equiv_pos_as_xyz')[1].strip().split('loop_')[0].split('\n\n')[0].splitlines()
        ops=[op.strip().strip("'").replace(' ','').split(',') for op in ops if op.strip()]
        assert len(ops)==24
    block=re.split(r'\n\s*_atom_site_label\s*\n',text,maxsplit=1)[1].split('loop_')[0].strip().splitlines()
    h=['_atom_site_label']
    while block and (not block[0].strip() or block[0].strip().startswith('_')):
        a=block.pop(0).strip()
        if a:h.append(a)
    a=defaultdict(F)
    for s in block:
        if not s.strip():continue
        row=dict(zip(h,s.split()))
        site=row['_atom_site_label']
        el=row['_atom_site_type_symbol']
        pos={k:F(row['_atom_site_fract_'+k].split('(')[0]) for k in 'xyz'}
        occ=F(row['_atom_site_occupancy'].split('(')[0])
        if mod:
            mult=int(row['_atom_site_site_symmetry_multiplicity'])
        else:
            if (pos['x'],pos['y'])==(F('.3333'),F('.6667')):
                pos['x'],pos['y']=F(1,3),F(2,3)
            pts={tuple(trans(t,pos) for t in op) for op in ops}
            mult=len(pts)
        a[el]+=add(f,site,el,[float(t) for t in pos.values()],mult,occ,z)
    assert a==amounts(formula),(f,a)
    if f.startswith('ic6b'):
        q=F(re.search(r'0\.000000\s+(0\.4398)\(2\)\s+0\.000000',text)[1])
        assert 5+q/2==amounts('CaPd5.2199')['Pd']
    print(f,formula,z,{s:float(v) for s,v in a.items()})
parse_cif('cod1527060.cif','CaPd5')
parse_cif('ic020596m_si_001.cif','CaMg2')
parse_cif('ic6b01124_si_002.cif','CaPd5.219',True)
parse_cif('cod4344883.cif','CaPd5.219',True)
# Visually transcribed from Johnscher et al. table 3 (not italic theoretical rows).
s='Johnscher_2013_Tab3'; tot=defaultdict(F)
for site,el,xyz,mult,occ in [('4c','Ca',[.03241,.25,.10005],4,'.94'),('4c','Mg',[.03241,.25,.10005],4,'.06'),('4c','Pd',[.37578,.25,.88544],4,'1'),('8d','Mg',[.16774,.05683,.60470],8,'1')]:
    tot[el]+=add(s,site,el,xyz,mult,F(occ),4)
assert tot==amounts('Ca0.94Mg2.06Pd')
save('sites.csv','source site el x y z multiplicity occ Z count_per_formula',sites)
for p in ['f3454337.json','f3454334.json','f3606720.json','f3606714.json']:
    r=js(p)['files'][0]; b=(d/r['name']).read_bytes()
    assert len(b)==r['size'] and md5(b).hexdigest()==r['computed_md5']
entries={r['path']:r['sha256'] for r in map(json.loads,filter(str.strip,read("download.jsonl").splitlines())) if 'sha256' in r}
for f,sha in entries.items(): assert sha256((d/f).read_bytes()).hexdigest()==sha,f
print('Checked',len(checks),'scenarios against',len(reg),'prior formulas,',len(entries),'hashes incl. non-article HTTP responses')
