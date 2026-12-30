"""Build metadata and solution table, only from local evidence. Does not rewrite registered amendments and replacements."""
from pathlib import Path
from fractions import Fraction as Q
import csv,json,re
d = Path(__file__).resolve().parent
def read(name):
    return (d/name).read_text('utf-8-sig')
def csvin(name):
    return list(csv.DictReader(read(name).splitlines()))
def save(name,header,rows):
    with (d/name).open('w',encoding='utf-8-sig',newline='') as fh:
        w=csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
def xyz(form):
    m=re.findall(r'([A-Z][a-z]?)([0-9.]+)?',form)
    assert ''.join(e+n for e,n in m)==form
    a={e:Q(n or 1) for e,n in m}
    return [a.get(e,0)/sum(a.values()) for e in ['Al','Co','Ho']]
def compare(form):
    p=xyz(form)
    dist,f=min((sum(abs(j-k) for j,k in zip(xyz(q),p)),q) for q in old)
    assert dist>0
    return [*map(float,p),f,float(100*dist)]
old=[v['registered_formula'] for v in csvin('comparison.csv')]
assert len(set(old))==30
rows=[]
for r in csvin('replacements.csv'):
    p=r['formula']
    assert compare(p)[3]==r['replace_formula']=='Co5.5Ho'
    rows.append([p,*compare(p),r['source'],r['url']])
save('replacements_check.csv',['formula','Al','Co','Ho','nearest','L1_atpct','source','url'],rows)
rows=[]
for i,p in enumerate(['HoCo1.96Al0.04','HoCo1.92Al0.08','HoCo1.88Al0.12','HoCo1.8Al0.2','HoCo1.72Al0.28','HoCo1.6Al0.4','Ho2CoAl3']):
    x=Q([2,4,6,10,14,20,75][i],100)
    assert xyz(p)==[2*x/3,2*(1-x)/3,Q(1,3)]
    loc='Ivanova et al. (2014) Experimental, Fig. '+('1' if i<3 else '2') if i<6 else 'Meng et al. (2017), abstract, Fig. 1d'
    doi='10.1016/j.jallcom.'+('2013.12.171' if i<6 else '2017.04.321')
    rows.append([p,float(x),*compare(p),'C15 MgCu2','measured sample, not a phase boundary',loc,'https://doi.org/'+doi])
save('solid_solution.csv',['formula','x_Al_on_Co_site','Al','Co','Ho','nearest','L1_atpct','structure','use','source','url'],rows)

rows=[]
for n in ['61','62','63','64']:
    dc=json.loads(read('datct'+n+'.json'))['data']
    doi=json.loads(read('v'+n+'_c.json'))['message']['DOI']
    assert not json.loads(read('v'+n+'_s.json'))['openAccessPdf']['url']
    if not dc:
        rows.append([n,doi,'','','no linked DataCite record retrieved',''])
    for rec in dc:
        v=rec['attributes']
        assert v['relatedIdentifiers'][0]['relatedIdentifier']==doi
        csd=re.search(r'CSD (\d+)',v['titles'][0]['title'])[1]
        rows.append([n,doi,csd,v['doi'],'link verified, composition not disclosed by metadata','https://doi.org/'+v['doi']])
save('deposits.csv',['queue','paper','CSD','data_DOI','status','url'],rows)
print('Deposits:',len(rows)-2,'sample compositions: 7. Binary replacements verified against 30 coordinates.')
