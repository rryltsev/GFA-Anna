"""Screen static polymorphs without calling any potential."""
from frames import *
import spglib,re
from ase.io import read as atoms_read
def identify(at):
    cell=(at.cell.array,at.get_scaled_positions(),at.numbers)
    out={'volume_per_atom':at.get_volume()/len(at)}
    for label,eps in [('tight',.001),('medium',.01),('loose',.1)]:
        sym=spglib.get_symmetry_dataset(cell,symprec=eps)
        if sym is None:continue
        out[label]=sym.international
        out[label+'_no']=sym.number
        if label=='medium':
            out['std_N']=len(sym.std_types)
            c=Counter((chemical_symbols[k],s) for k,s in zip(at.numbers,sym.wyckoffs))
            out['wyckoff']=' '.join(el+':'+str(n)+s for (el,s),n in sorted(c.items()))
    return out
rows=[]; amap={}
for r in read(OUT/'intermetallics.csv'):
    at=atoms_read(ROOT/r['file'],format='vasp')
    out=identify(at)
    if r['system']!='pure':
        nom={i:float(v) for i,v in re.findall(r'([A-Z][a-z]?)([.0-9]+)',r['name'])}
        actual=counts(at.numbers)
        err=max(abs(actual.get(i,0)/len(at)-v) for i,v in nom.items())
        out['max_fraction_diff']=err
    rows.append(dict(series='A',id=r['name'],file=r['file'],counts=r['counts'],metadata_mp_id=r['mp_id'],**out))
    amap[r['file']]=rows[-1]
fm={r['id']:r for r in read(OUT/'FORM8.csv')}
for r in read(OUT/'B_static.csv'):
    p=ROOT/r['file']
    at=atoms_read(p,index=-1,format='traj')
    js=list((B.parents[1]/'structures/formation').glob('*/'+p.parent.name+'/*_metadata.json'))
    md,= [j for j in js if load(j)['benchmark_id']==r['benchmark_id']]
    path=md.with_name(md.name.replace('_metadata.json',''))
    initial=atoms_read(path,format='vasp')
    assert counts(at.numbers)==counts(initial.numbers)
    first=identify(initial)
    f=fm[r['benchmark_id']]
    a=amap[f['A_structure']] if len(counts(at.numbers))>1 else next(z for z in rows if z['series']=='A' and z['id']==r['part'])
    out=identify(at)
    rows.append(dict(series='B',id=r['id'],file=r['file'],counts=r['counts'],metadata_mp_id=load(md).get('material_id'),initial=path.relative_to(ROOT).as_posix(),initial_group=first.get('medium'),initial_group_01=first.get('loose'),**out,
        A_file=a['file'],A_group=a.get('medium'),same_sg_001=a.get('tight')==out.get('tight'),same_sg_01=a.get('medium')==out.get('medium'),same_sg_1=a.get('loose')==out.get('loose'),A_group_loose=a.get('loose'),B_minus_A_V=out['volume_per_atom']-a['volume_per_atom'],B_stress_GPa=str((at.get_stress()/GPa).tolist())))
assert len(rows)==242
save('symmetry',rows)
print('Symmetry',len(rows),'max fraction error',max(z.get('max_fraction_diff',0) for z in rows))
