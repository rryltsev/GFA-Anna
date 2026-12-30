"""Independent screening of published sizes. No network, predictions or target conversion."""
from pathlib import Path as P
import csv, re, json, hashlib
from collections import Counter
import pymupdf as fitz

def table(path,sep=','):
    with P(path).open(encoding='utf-8-sig',newline='') as fp:
        return list(csv.DictReader(fp,delimiter=sep))

def out(path,cols,rows):
    with P(path).open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(cols.split(','))
        w.writerows(rows)

def comp(f):
    c=re.findall(r'([A-Z][a-z]?)([0-9]+(?:\.[0-9]+)?)',f)
    assert ''.join(''.join(p) for p in c)==f
    assert abs(sum(float(n) for e,n in c)-100)<1e-5
    return tuple(sorted((e,float(n)) for e,n in c))
def system(f):
    return '-'.join(e for e,n in comp(f))
def author(k):
    j=json.loads(P(k+'.json').read_text())['message']
    return (j['title'][0].lower(),[x['family'] for x in j['author']])
def body(a,i):
    return ' '.join(a[i-1].get_text().split())
def sha(f):
    return hashlib.sha256(P(f).read_bytes()).hexdigest()
mask_path='../../../round8/mining/excluded.txt'
mask=set(P(mask_path).read_text(encoding='utf-8-sig').splitlines())
strict='../../../round8/Dmax_строго.csv'
systems={r['Система'] for r in table(strict,';')}
assert len(mask)==762 and len(systems)==9 and not mask&systems
r8='../../../round8/Резерв.csv'
night=['../../Резерв_01.csv']+[f'../../w0{i}/Резерв_0{i}.csv' for i in range(2,7)]
registry=[(p,r['Система'],r['Состав, ат.%']) for p in [r8]+night for r in table(p,';')]
assert sum(p!=r8 for p,s,f in registry)==38
assert any(f=='Sr60Mg18Zn22' and s=='Mg-Sr-Zn' for p,s,f in registry)
assert 'Mg-Sr-Zn' not in mask|systems
jilani='../../w03/light/Jilani.pdf'
laws='../../../expansion/rare/all_mg.tsv'
jmap='../../../expansion/rare/notes.md'
lf=[r['formula'] for r in table(laws,'\t') if 'Pd' in r['formula']]
l0={comp(f) for f in lf}
assert len(l0)==24 and {system(f) for f in lf}=={'Ca-Mg-Pd','Mg-Pd-Yb'}<=systems
assert author('JV1')==author('JV2')
with fitz.open(jilani) as d:
    assert 'converted to diameter' in body(d,139) and '0.7' in body(d,139)
    assert 'wedge-shaped' in body(d,186)
    assert 'amorphous tip region' in body(d,189)
    tab=body(d,189)
    rows=re.findall(r'(Mg[\d.]+Pd[\d.]+(?:Ca|Yb)[\d.]+)\s+(<?\d+)\s+(\d+)',tab)
    assert len(rows)==len({f for f,z,v in rows})==24
    jcomp={comp(f) for f,z,v in rows}
    assert len(jcomp)==24 and not l0&jcomp
    assert all(85<=dict(c)['Mg']<=87 for c in jcomp)
    assert all(67.5<=dict(c)['Mg']<=77.5 for c in l0)
predicated=['Mg87Pd7Ca6','Mg86.5Pd7.5Ca6','Mg86.43Pd7.69Ca5.88','Mg86.5Pd7.5Yb6','Mg86.43Pd7.69Yb5.88']
check=[]
for i,(f,z,v) in enumerate(rows,1):
    proxy=round(int(z.lstrip('<'))/0.7)
    assert int(v)==proxy
    assert (f in predicated)==(670<=int(z.lstrip('<'))<=750)
    check.append([i,system(f),f,z,v,proxy,int(z.startswith('<')),int(f in predicated),int(comp(f) in l0),'wedge only. Diameter column follows Eq. 4.1, not a rod limit.'])
out('jilani_checks.csv','row_index,system,formula,Zc_um,reported_Dc_um,round_displayed_Zc_div0.7,upper_censored_Zc,listed_1mm_in_journal_abstract,overlap_Laws2017,reason',check)
assert sum(x[6] for x in check)==3 and sum(x[7] for x in check)==5
assert Counter(x[1] for x in check)==Counter({'Ca-Mg-Pd':18,'Mg-Pd-Yb':6})
orig04=['Ca64Mg15Zn21','Ca59.5Mg16.5Zn24','Ca55Mg18Zn27','Ca54Mg18Cu28','Ca55Mg20Cu25','Ca57Mg19Cu24','Ca45Mg19Cu36','Ca60Mg16Al24','Ca63Al22Cu15','Ca58Mg18Zn12Cu12','Ca47Mg19Zn7Cu27','Ca50Y12Mg15Cu23','Ca48Mg13Al19Zn20','Ca60Mg9Al11Cu20','Ca50Y10Mg15Zn10Cu15','Ca46Mg15Al4Ag5Cu30']
senkov=[[i,f,system(f),len(comp(f)),int(system(f) in mask),'plate 1 mm','10.1557/PROC-806-MM2.8','Table 2'] for i,f in enumerate(orig04,1)]
assert sum(r[3]==3 for r in senkov)==9 and all(r[3]>3 or r[4]==1 for r in senkov)
out('Senkov_control.csv','row,formula,system,n,masked_762,geometry,doi,locator',senkov)
oldsr='../../../round3/light/Sr.pdf'
with fitz.open(oldsr) as d:
    assert 'at least 3 mm' in body(d,1)
    assert 'less than 5%' in body(d,2)
    assert 'Sr60Mg18Zn22 58 101 291 353' in body(d,5)
out('old_light.csv','source,system,formula',[(p,s,f) for p,s,f in registry if set(s.split('-'))&{'Mg','Ca','Yb','Sr','Zn'}])
inputs=[mask_path,strict,r8,*night,jilani,laws,jmap,oldsr,'JV1.json','JV2.json','Sr09_1.jpg','CN102002648B.pdf','../../w06/minor/index.csv','../../w06/ni/reserve.csv','../../../round8/light/index.csv','../../w03/light/citing.csv']
P('inputs.json').write_text(json.dumps({f:sha(f) for f in inputs},indent=1,ensure_ascii=False),encoding='utf8')
print('T5.5',len(check),'wedges, censored',sum(x[6] for x in check),'prior Mg-Pd entries',len(l0),'overlap 0')
print('Registry round8',len(registry)-38,'nightly 38. Senkov 16 plates, 9 excluded ternaries.')
