"""Recreate original-system checks without fitting to R9 or reading its observations."""
import argparse
import csv
import hashlib
from io import StringIO
from itertools import combinations, permutations
import json
from pathlib import Path
import re
import subprocess
import numpy as np
import pandas as pd
from criteria import (scores, mismatch, PUBLISHED, VINCENT, LEE, ATOMIC, HEAT, MODELS,
                      estimate, directional, gallego, equiatomic, configurational)

HERE = Path(__file__).resolve().parent
PAPERS = HERE.parent/'papers'
DOCS = {
    'bhatt':('1-s2.0-S0966979506002937-main.pdf',6,'2fc833a053301646699ba695a882154d1d198189aad03a3e074e88418f3f32d6'),
    'rao':('ramakrishnarao2012.pdf',5,'6853a56db4e3222f4ee53fe3fe489b369b3b4a91ac25be21cd0047af4f96450f'),
    'vincent':('vincent2012.pdf',5,'758b23b07be0741b4ad2695e89cba7a67b63df026fe11dd3724d238e8f3181be')}


def dump(path,data):
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')


def save(out,name,rows):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.15g')


def extract(out):
    """Transcriptions are checked in. Only render the cited figures when rebuilding."""
    tables = {}
    for tag,(name,n,sha) in DOCS.items():
        dest = out/'vlm'/tag
        (dest/'assets').mkdir(parents=True,exist_ok=True)
        data = (HERE/(tag+'.jsonl')).read_text(encoding='utf8')
        pages = list(range(1,n+1))
        rows = [json.loads(line) for line in data.splitlines()]
        assert hashlib.sha256((PAPERS/name).read_bytes()).hexdigest()==sha
        assert len(set(r['id'] for r in rows))==len(rows)
        assert sorted(set(r['page'] for r in rows))==pages
        assert [r['id'] for r in rows]==sorted(r['id'] for r in rows)
        (dest/'blocks.jsonl').write_text(data,encoding='utf8')
        doc=[]
        for i,r in enumerate(rows):
            p=r['page']
            if r['order']==1:
                doc.append(f"## PDF {p} / p. {r['printed']}")
            doc.append(f"**{r['id']}**  \n"+r['content'])
            if r['type']=='table':
                t=pd.DataFrame(list(csv.DictReader(StringIO(r['csv']))))
                t.insert(0,'id',r['id'])
                tables[r['key']]=t
                doc.append('\n'.join(['| '+' | '.join(t.columns[1:])+' |',
                                       '|'+'---|'*(len(t.columns)-1)]+
                           ['| '+' | '.join(v[1:])+' |' for v in t.values]))
            if r['type']=='figure':
                assert r['caption_id']==rows[i+1]['id']
                img=dest/r['asset']
                x,y,w,h=r['xywh1470']
                render=subprocess.run(['pdftoppm','-singlefile','-scale-to','2940','-png','-f',str(p),'-l',str(p),
                                 '-x',str(2*x),'-y',str(2*y),'-W',str(2*w),'-H',str(2*h),name],
                                 cwd=PAPERS,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
                assert render.stdout.startswith(b'\x89PNG'),render.stderr
                img.write_bytes(render.stdout)
                assert img.stat().st_size>2000
                doc.append(f"![{r['content']}]({r['asset']})")
        (dest/'document.md').write_text('\n\n'.join(doc)+'\n',encoding='utf8')
        dump(dest/'manifest.json',dict(source=name,sha256=sha,method='builtin_vlm',
             reason='No working MinerU token. Rendered locally with pdftoppm and reviewed visually.',
             pages=n,requested=pages,processed=pages,reviewed=pages,missing_pages=[],
             scope='Selected equations, parameters, contour figures, quantitative checks and references only. Not a full text transcription.',
             checks='Signs, units, subscripts, source rows, figure labels, references and page order. Figures not digitized. Original compositions retained, variable notation expanded for Rao.',
             schema='id, page (PDF, 1-based), printed, order, type, content. Optional key and csv, asset and caption_id. xywh1470 is crop in px at 1470 px long edge.',
             document='document.md',blocks='blocks.jsonl',figures=sum(r['type']=='figure' for r in rows)))
    return tables


def parse(formula):
    pairs=re.findall(r'([A-Z][a-z]?)([\d.]+)',formula)
    assert ''.join(a+b for a,b in pairs)==formula
    return {a:float(b) for a,b in pairs}


def evaluate(formula,kind):
    at=parse(formula)
    e=tuple(at)
    row=np.array(list(at.values()),float)
    x=(row/row.sum())[None,:]
    radii=ATOMIC if kind.startswith('B') else LEE
    m=mismatch(x,[radii.get(i,np.nan) for i in e])[0]
    s=configurational(x)[0]
    h=(equiatomic(e,x) if kind in ('B1','B2','B3') else gallego(e,x))[0]
    return dict(sum_printed=row.sum(),normalized=not bool(np.isclose(row.sum(),100)),
                H_calc=h,M_calc=m,S_calc=s,PHS_calc=h*m,PHSS_calc=h*m*s)


def points(out,tables):
    rows=[]
    for key,t in tables.items():
        for r in t.to_dict('records'):
            q=evaluate(r['formula'],key)
            for k in ('S','H','M','PHS','PHSS'):
                if k in r:
                    q['delta_'+k]=q[k+'_calc']-float(r[k])
            if 'PHSS' in r:
                q['PHSS_from_printed']=float(r['S'])*float(r['PHS'])
                q['PHSS_arithmetic_error']=q['PHSS_from_printed']-float(r['PHSS'])
            if 'PHS' in r and 'H' in r:
                q['PHS_from_printed']=float(r['H'])*float(r['M'])
                q['PHS_arithmetic_error']=q['PHS_from_printed']-float(r['PHS'])
            rows.append(dict(table=key,system='-'.join(parse(r['formula'])),**r,**q))
    data=pd.DataFrame(rows)
    save(out,'examples',data)
    selected=[]
    for e,g in data[data.table=='V1'].groupby('system'):
        ref=g[g.selected=='1'].formula.item()
        index=g.PHS_calc.idxmin() if 'Cu' in e else g.PHS_calc.idxmax()
        pick=g.loc[index,'formula']
        selected.append(dict(system=e,expected=ref,computed=pick,match=pick==ref,
                             worst_error=float(g.delta_PHS.abs().max())))
    save(out,'vincent_choices',selected)
    assert len(selected)==4 and all(d['match'] for d in selected)
    for field in ('S','H','M','PHS','PHSS'):
        data['abs_'+field]=data['delta_'+field].abs()
    summary=[]
    for table,g in data.groupby('table'):
        summary.append(dict(table=table,n=len(g),normalized=int(g.normalized.sum()),
                            **{k+stat:fn(g['abs_'+k]) for k in ('S','M','H','PHS','PHSS')
                               for stat,fn in [('_MAE',pd.Series.mean),('_max_abs',pd.Series.max)]}))
    save(out,'table_errors',summary)
    w=[]
    for key,t,elem,reported in [('Rmix',tables['Rmix'],'Cu Zr Ag Ti',[50.5,39.5,4,6]),
                                ('Vmix',tables['V1'].query("selected=='1'"),'Cu Zr Ag Hf',[51.2,30.2,4.6,14])]:
        x=np.array([[parse(f).get(el,0.) for el in elem.split()] for f in t.formula])
        weights=t.PHS.astype(float).values
        composition=weights@x/weights.sum()
        for k,v,r in zip(elem.split(),composition,reported):
            w.append(dict(case=key,element=k,sum_PHS=weights.sum(),derived_at_pct=v,
                          reported_at_pct=r,delta=v-r))
    save(out,'design',w)
    series=[]
    for section,g in tables['R3'].groupby('section'):
        y=g.D.astype(float).values
        for name in ('PHS','PHSS'):
            score=g[name].astype(float).values
            series.append(dict(table='R3'+section,n=len(y),criterion=name,
                               r2_all_rows=np.corrcoef(score,y)[0,1]**2))
    save(out,'rao_correlations',series)
    return data


def input_checks(out):
    direct=[]
    for (i,j),v in PUBLISHED.items():
        q=estimate(i,j)
        direct.append(dict(solute=i,solvent=j,published=v,model=q,error=q-v,
                           matches_integer=round(q)==v,source='Vincent' if (i,j) in VINCENT else 'Bhatt'))
    save(out,'directional_controls',direct)
    assert sum(r['matches_integer'] for r in direct if r['source']=='Vincent')==12
    # Only element names, never experimental diameters or rankings.
    systems='Ag-Mg-Yb Al-C-La Al-Co-Ho B-Co-W Ca-Mg-Pd Ce-Cu-Ga Cu-Mg-Yb Mg-Pd-Yb Mg-Yb-Zn'.split()
    coverage=[]
    for system in systems:
        e=system.split('-')
        for i,j in permutations(e,2):
            coverage.append(dict(system=system,solute=i,solvent=j,atom_i_pm=ATOMIC.get(i),lee_i_pm=LEE.get(i),
                                 H_eq=HEAT.get(tuple(sorted((i,j)))),H_direct=directional(i,j),
                                 source='printed' if (i,j) in PUBLISHED else 'estimate'))
    save(out,'r9_inputs',coverage)
    assert pd.DataFrame(coverage).notna().all().all()
    return systems


def maps(out,tables):
    summary=[]
    grid=np.array([(i,j,100-i-j) for i in range(101) for j in range(101-i)],float)/100
    (out/'author_maps').mkdir(exist_ok=True)
    for system in ['Zr-Cu-Al','Cu-Zr-Hf','Cu-Zr-Ag','Cu-Ag-Hf','Zr-Ag-Hf']:
        e=system.split('-')
        b=e[2]=='Al'
        m=mismatch(grid,[(ATOMIC if b else LEE)[i] for i in e])
        s=configurational(grid)
        h=gallego(e,grid)
        raw=dict(fractions=grid,S=s,M=m,H_Gallego=h,PHS_Gallego=h*m,PHSS_Gallego=h*m*s)
        if b:
            h2=equiatomic(e,grid)
            raw.update(H_equiatomic=h2,PHS_equiatomic=h2*m)
        np.savez_compressed(out/'author_maps'/(system+'.npz'),**raw)
        for key,y in raw.items():
            if key=='fractions':
                continue
            if key.startswith('PHS'):
                allowed=(s>=(.8 if b else .9))&(s<=1)
            else:
                allowed=np.ones(len(y),bool)
            for name,fun in [('min',np.argmin),('max',np.argmax)]:
                i=np.where(allowed)[0][fun(y[allowed])]
                summary.append(dict(system=system,quantity=key,extreme=name,value=y[i],
                                    composition=''.join(f'{k}{v:.0f}'for k,v in zip(e,100*grid[i])),
                                    n_admissible=allowed.sum(),entropy=s[i]))
    save(out,'map_extrema',summary)


def invariants(out,systems):
    x=np.random.default_rng(20261228).dirichlet([1,1,1],size=512)
    checked=[]
    for key in systems+['Cu-Zr-Hf','Zr-Cu-Al']:
        e=key.split('-')
        p=scores(e,x)
        assert all(np.isfinite(y).all() for y in p.values())
        for perm in permutations(range(3)):
            q=scores([e[k] for k in perm],x[::-1,perm])
            for name in MODELS:
                np.testing.assert_allclose(p[name],q[name][::-1],rtol=0,atol=1e-13)
        for db in [LEE,ATOMIC]:
            r=np.array([db[k]for k in e],float)
            a,b,c=(x@np.stack([r,r**2,r**3],1)).T
            z=1/.36
            reference=3*(z-1)*(1-a*b/c)+(z*(z-1)-np.log(z))*(1-b**3/c**2)
            np.testing.assert_allclose(mismatch(x,r),reference,rtol=0,atol=2e-14)
            np.testing.assert_allclose(mismatch(x,r),mismatch(x,2*r),rtol=0,atol=1e-14)
        checked.append(dict(system=key,permutations=6,n=len(x),identity='ok',finite='ok'))
    assert np.array_equal(mismatch(x,[1,1,1]),np.zeros(len(x)))
    assert all(np.isnan(v).all() for v in scores(('Xx','Ag','Cu'),x).values())
    assert np.isclose(gallego(('Cu','Zr'),np.array([[.5,.5]]))[0],-23.5)
    assert np.isclose(equiatomic(('Cu','Zr'),np.array([[.5,.5]]))[0],-23.)
    save(out,'checks',checked)


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    tables=extract(out)
    data=points(out,tables)
    systems=input_checks(out)
    maps(out,tables)
    invariants(out,systems)
    print('Checked',len(data),'published rows,',len(tables),'sets,',len(systems),'systems and 5 author maps')
    print('Vincent V1 max error',data[data.table=='V1'].delta_PHS.abs().max())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=HERE.parent/'proof/physics')
    run(p.parse_args().out)
