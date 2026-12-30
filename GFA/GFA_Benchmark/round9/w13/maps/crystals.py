"""Rebuild multiplicities of downloaded COD sites using their symmetries.
Limited parser for the specific simple CIF loops, not a general converter.
"""
from local import *
from fractions import Fraction
def term(s,z):
    # CIF operators are sums of signed letters and numeric offsets.
    assert re.fullmatch(r'[+-]?(?:[xyz]|\d+(?:/\d+)?)(?:[+-](?:[xyz]|\d+(?:/\d+)?))*',s),s
    v=0.
    for sign,k in re.findall(r'([+-]?)([xyz]|\d+(?:/\d+)?)',s):
        v+=(-1 if sign=='-' else 1)*(z['xyz'.index(k)] if k in 'xyz' else float(Fraction(k)))
    return v%1
def count(op,z,tol):
    seen=[]
    for p in op:
        site=np.array([term(x,z) for x in p])
        if seen:
            delta=site-np.array(seen)
            dist=np.max(abs(delta-np.rint(delta)),axis=1)
            if min(dist)<tol:continue
        seen.append(site)
    return len(seen)
def number(s):return float(re.sub(r'\(\d+\)$','',s))
def inspect(p):
    raw=txt(p.name)
    rest=raw.split('loop_')
    blocks=[q.strip().splitlines() for q in rest[1:]]
    lines=next(q for q in blocks if q[0] in ('_space_group_symop_operation_xyz','_symmetry_equiv_pos_as_xyz'))
    ops=[q.strip().strip("'").replace(' ','').split(',') for q in lines[1:] if q.strip() and not q.startswith('_')]
    assert all(len(v)==3 for v in ops)
    sites=next(q for q in blocks if q[0]=='_atom_site_label')
    headers=[s.split()[0] for s in sites if s.startswith('_atom_site_')]
    nz=number(re.search(r'(?m)^_cell_formula_units_Z\s+(\S+)',raw)[1])
    formulas=re.search(r"(?m)^_chemical_formula_sum\s+(.+)$",raw)[1].strip().strip("'").replace(" ","")
    fp=form(formulas)
    sums=defaultdict(float)
    details=[]
    for l in sites[len(headers):]:
        if not l.strip():continue
        if l.startswith('_'):break
        assert len(l.split())==len(headers),l
        s={k[len('_atom_site_'):]:v for k,v in zip(headers,l.split())}
        sym=re.match(r'[A-Z][a-z]?',s['label'])[0]
        z=[number(s['fract_'+i]) for i in 'xyz']
        occ=number(s.get('occupancy','1'))
        m=count(ops,z,.0013)
        m2=count(ops,z,.002)
        printed=s.get('symmetry_multiplicity','')
        # Older reports may give the order of the site-symmetry group here.
        assert m==m2
        if printed:
            if p.stem=='4344612':assert m*int(printed)==len(ops)
            else:assert m==int(printed)
        sums[sym]+=m*occ
        details.append([p.stem,s['label'],sym,*z,occ,len(ops),m,m*occ,nz,m*occ/nz,printed])
    err=max(abs(sums[k]/nz-fp.get(k,0)) for k in set(fp)|set(sums))
    return [p.stem,formulas,*[round(sums.get(k,0),7) for k in ('B','Co','W','Ce','Cu','Ga','Yb')],len(ops),nz,round(err,8),url(p.name),sha(p.name)],details
def main():
    records=[];sites=[];matches=[]
    scope=sorted(D.glob('*.cif'))
    for p in scope:
        try:
            rec,list0=inspect(p)
            records.append(rec);sites.extend(list0)
            if rec[-3]>.0001:
                assert p.stem=='1540251' and rec[-3]==.01
                print('Rounded 0.33/0.67 occupations',p.name,rec[:12])
        except Exception as e:
            print('exception',p,e);raise
    save('cif_summary.csv','COD formula B_cell Co_cell W_cell Ce_cell Cu_cell Ga_cell Yb_cell operations Z max_cell_per_Z_error URL sha256',records)
    save('cif_sites.csv','COD label element x y z occupancy operations multiplicity atoms_cell Z atoms_per_formula printed_multiplicity',sites)
    lookup={}
    for p in [*D.glob('COD_*.csv'),*D.glob('*_COD.csv')]:
        for a in read(p.name):
            lookup[a['file']]=a
    for rec in records:
        n,f=rec[:2]
        if n not in lookup:
            assert n=='1511737'
            continue
        a=lookup[n]
        assert form(f)==form(a['formula']),(n,f,a['formula'])
        matches.append([n,f,a['sg'],a['year'],a['authors'],a['title'],a['journal'],a['volume'],a['firstpage'],a['lastpage'],a['doi'],'https://www.crystallography.net/cod/'+n+'.html'])
    save('cif_index.csv','COD formula SG year authors title journal volume first last DOI URL',matches)
    print('CIF files:',len(records),'sites:',len(sites),'checked bibliographic records:',len(matches))
if __name__=='__main__':main()
