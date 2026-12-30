"""Earlier, independent homogeneity range. Do not pool different temperatures."""
from util import *
a='Grin90_o.json'
p=data(a)['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']['description']['$']
assert 'solid solution CeCuxGa4' in p and 'BaAl4' in p
m=re.search(r'homogeneous region at (\d+)°C .*? ranging from x = (\d+\.\d+) to x = (\d+\.\d+)',p)
t,xlo,xhi=map(float,m.groups())
assert (t,xlo,xhi)==(600.,.4,1.7)
doi=data("Grin90_c.json")["message"]["DOI"]
assert doi.lower()=='10.1016/0022-5088(90)90352-k'
base=read("Ce_segment.csv")
assert len(base)==2
rows=[]
for j,x in enumerate([xlo,xhi]):
    b=base[j]
    formula=f'CeCu{x:g}Ga{4-x:g}'
    p=frac(formula,b['system']).round(12)
    assert np.max(np.abs(np.array([.2,x/5,(4.-x)/5])-p))<1e-12
    rows.append([b['system'],b['phase'],j,*p,formula,b["replace_a"],b["replace_b"],int(t),t+273.15,x,'reported_homogeneity_limit_abstract',doi,'Grin, Hiebl, Rogl, Noël, J. Less-Common Met. 162(2) (1990) 371–377, abstract, sentence 3','https://doi.org/'+doi,'','',url(a),sha(a)])
for f in [b["replace_a"],b["replace_b"]]:
    p=frac(f,'Ce-Cu-Ga')
    assert p[0]==.2 and xlo<5*p[1]<xhi
save("Ce_segment600.csv",list(b)+["abstract","abstract_sha256"],rows)
print(rows)
