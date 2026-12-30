from pathlib import Path
from pycalphad import Database,Model,variables as v, equilibrium,calculate,Workspace
from pycalphad.core.utils import filter_phases
import numpy as np
import warnings
from copy import deepcopy
root=Path(__file__).resolve().parent
elements=['AL','NI','ZR','VA']
models={'A':('AlNi-97Ans','AlZr-15Fis','NiZr-07Wan'),'B':('AlNi-97Ans','AlZr-20Lon','NiZr-07Wan'),'C':('AlNi-97Ans','AlZr-15Fis','NiZr-20Jan'),'D':('AlNi-97Ans','AlZr-01Wan','NiZr-07Wan'),'E':('AlNi-01Dup-4sl','AlZr-15Fis','NiZr-07Wan')}
def build(name='A'):
 dbs=[Database(str(root/'tdb'/(i+'.tdb'))) for i in models[name]]
 base=dbs[0]
 def index(r):return (r['phase_name'],r['constituent_array'],r['parameter_type'],r['parameter_order'])
 reg={index(r):r for r in base._parameters.all()}
 for new in dbs[1:]:
  for f,u in new.symbols.items():
   if f in base.symbols:assert str(base.symbols[f])==str(u),('symbol',f,str(base.symbols[f])[:50],str(u)[:50])
   else:base.symbols[f]=u
  base.elements.update(new.elements);base.species.update(new.species)
  base.refstates.update(new.refstates);base._structure_dict.update(new._structure_dict)
  for p,phase in new.phases.items():
   if p not in base.phases:base.phases[p]=phase
   else:
    z=base.phases[p]
    assert z.sublattices==phase.sublattices and z.model_hints==phase.model_hints,(p,z.model_hints,phase.model_hints)
    z.constituents=tuple(a|b for a,b in zip(z.constituents,phase.constituents))
  for r in new._parameters.all():
   k=index(r)
   if k in reg:assert str(reg[k]['parameter'])==str(r['parameter']),(k,reg[k],r)
   else:
    base._parameters.insert(dict(r))
    reg[k]=r
 return base
if __name__=='__main__':
 for i in models:
  try:
   db=build(i)
   print(i,len(db.phases),len(db._parameters.all()),filter_phases(db,elements))
   print('elements',db.elements)
  except Exception as e:print('ERROR:',i,str(e)[:490])
