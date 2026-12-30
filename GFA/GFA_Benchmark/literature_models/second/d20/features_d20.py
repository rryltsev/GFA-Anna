"""D20 Table 2. Pure vectorized implementation, using elementy as data only."""
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.special import xlogy
import ast,zipfile
def extract(whl):
    data={}
    orbital_names={}
    with zipfile.ZipFile(whl) as z:
        tree=ast.parse(z.read('elementy/elements.py').decode())
    for stmt in tree.body:
        if not isinstance(stmt,ast.Assign) or not isinstance(stmt.value,ast.Call):continue
        obj={}
        dd=stmt.value.keywords[0].value
        for k,v in zip(dd.keys,dd.values):
            if k.value=='orbitals':
                orbitals=[]
                for entry in v.elts:
                    if isinstance(entry,ast.Starred):
                        assert entry.value.attr=='orbitals'
                        orbitals+=orbital_names[entry.value.value.id]
                    else:orbitals.append(ast.literal_eval(entry))
                orbital_names[stmt.targets[0].id]=orbitals
                obj[k.value]=orbitals
            else:obj[k.value]=ast.literal_eval(v)
        obj['radius']=next((obj[k] for k in ('radius_USE','radius_empirical','radius_metallic','radius_covalent') if obj.get(k) is not None),None)
        valence=obj.get('valence_electrons',0)
        nel=0;orb={'s':0,'p':0,'d':0,'f':0}
        for o in reversed(obj['orbitals']):
            if nel>=valence:break
            nel+=o['electrons']
            orb[o['orbital'][-1]]+=o['electrons']
        for k,v in orb.items():obj['n_'+k]=v
        data[obj['symbol']]=obj
    return data

TABLE = extract(Path(__file__).with_name('elementy.whl'))
BOTH = ("mendeleev_universal_sequence debye_temperature fusion_enthalpy valence "
        "valence_electrons electron_affinity thermal_conductivity thermal_expansion group").split()
MEANS = BOTH + "vaporisation_enthalpy period mendeleev_modified".split()
DEVS = BOTH + ("density mendeleev_pettifor neutrons cohesive_energy melting_temperature "
               "chemical_hardness chemical_potential radius wigner_seitz_electron_density").split()
EXTRA = "mass n_p volume_miedema electronegativity_miedema".split()


class MissingProperties(ValueError):
    pass


def _transition(e):
    return e not in ('Ca','Sr','Ba') and TABLE[e]['series']=='transition_metal'


def _k(e):
    if e in ('Ca','Sr','Ba'):
        return .04
    if e in ('Ru','Rh','Pd','Os','Ir','Pt','Au'):
        return .07
    if TABLE[e]['series']=='alkaliMetal':
        return .14
    return {2:.1, 3:.07}.get(TABLE[e]['valence_electrons'], .04)


def features(elements, x, as_dict=False):
    x = np.asarray(x, dtype=float)
    assert x.ndim == 2 and x.shape[1] == len(elements)
    assert (x >= 0).all() and np.allclose(x.sum(1), 1., rtol=1e-6)
    required = sorted(set(MEANS + DEVS + EXTRA))
    missing = [e+'.'+k for e in elements for k in required+['series','structure']
               if TABLE.get(e,{}).get(k) is None]
    if missing:
        raise MissingProperties(','.join(missing))
    a = {k: np.array([TABLE[e][k] for e in elements], float) for k in required}
    out = {k:x@a[k] for k in MEANS}
    for k in DEVS:
        out[k+'_dev'] = np.sqrt((x * (a[k] - (x@a[k])[:,None])**2).sum(1))
    out['EsnPerMn'] = out['period']/out['mendeleev_universal_sequence']
    for k in ['series','structure']:
        labels = np.array([TABLE[e][k] for e in elements])
        fractions = x @ (labels[:,None] == np.unique(labels))
        out[k+'_dev'] = -xlogy(fractions,fractions).sum(1)
    r = a['radius']
    diameter = 2*r
    m2, m3 = x@diameter**2, x@diameter**3
    y1 = y2 = distortion = H = 0.
    n = a['wigner_seitz_electron_density']
    phi, v = a['electronegativity_miedema'], a['volume_miedema']
    for i,j in combinations(range(len(elements)), 2):
        e,f = elements[i], elements[j]
        u,w = x[:,i], x[:,j]
        di,dj = diameter[i],diameter[j]
        diff = u*w*(di-dj)**2
        y1 += diff*(di+dj)/m3
        y2 += diff*di*dj*m2/m3**2
        # metallurgy 0.0.16 radii.py uses the first (larger) fraction twice.
        distortion += u*w*np.abs(np.maximum(u,w)*(r[i]+r[j])/(x@diameter)-1.)
        types = int(_transition(e))+int(_transition(f))
        P, R = [10.6, 12.3, 14.1][types], 0.
        if types==1:
            if any(TABLE[s].get('miedema_R') is None for s in (e,f)):
                raise MissingProperties(e+'-'+f+'.miedema_R')
            R = TABLE[e]['miedema_R']*TABLE[f]['miedema_R']
        dphi = phi[i]-phi[j]
        gamma = -P*dphi**2 + 9.4*P*(n[i]**(1/3)-n[j]**(1/3))**2 - R
        vi, vj = v[i], v[j]
        for _ in range(10):
            num = u*vi**(2/3)
            denom = num+w*vj**(2/3)
            s = np.divide(num,denom,out=np.zeros_like(u),where=denom!=0)
            vi = v[i]**(2/3)*(1+_k(e)*(1-s)*dphi)
            vj = v[j]**(2/3)*(1-_k(f)*s*dphi)
        H += u*w*((1-s)*vi+s*vj)*2*gamma/(n[i]**(-1/3)+n[j]**(-1/3))
    y3, z = m2**3/m3**2, 1/(1-.64)
    mismatch = (1.5*(z*z-1)*y1+1.5*(z-1)**2*y2
                -(1-y3)*(.5*(z-1)*(z-3)+np.log(z)))
    S = -xlogy(x,x).sum(1) + mismatch
    tm, mass, density = a['melting_temperature'], a['mass'], a['density']
    T = x@tm
    Vm, C = mass/density*1e-6, 6.63e-34*6.022e23
    eta = 3.077e-3*np.sqrt(mass/1000*tm)/Vm
    gm = 8.31*(x@(tm*np.log(eta*mass/1000/(C*density*1000))))
    out.update(mixing_Gibbs_free_energy=H*1000-8.31*T*S, mixing_entropy=S,
               viscosity=C/(x@Vm)*np.exp((gm-.155*H)/(8.31*T)),
               lattice_distortion=distortion, p_valence=(x@a['n_p'])/out['valence_electrons'],
               mixing_PHSS=H*S*mismatch)
    assert len(out) == 39
    A = np.column_stack(list(out.values()))
    if not np.isfinite(A).all():
        raise MissingProperties('-'.join(elements)+'.nonfinite')
    return out if as_dict else A
