"""Check Ren et al. 2018 primary scans and Matminer labels.

Sources: https://doi.org/10.1126/sciadv.aaq1566
         https://doi.org/10.18126/M2B06M
         https://github.com/fang-ren/Discover_MG_CoVZr/commit/667a90bc02c3679014e80f04b558d2e3e6cb91b3
Run python check_ren.py [optional_path_to_glass_ternary_hipt.json.gz].
Inputs: original authors' CLEANED_*.csv files under ren/ and optional Matminer file.
The script does not require a network connection. All concentration columns are at. %.
FeTiNb uses the Fe_adjusted, Ti_adjusted and Nb_adjusted columns following
scripts/figure_plotters/FigureS4_FeTiNb.py in the linked repository.
Two alternative widths are present for CoTiZr. Their binary indicators coincide.
"""
from pathlib import Path
import re, csv, json, gzip, hashlib, sys
D=Path(__file__).resolve().parent
DATA=D/'ren'
MM=Path(sys.argv[1]) if len(sys.argv)>1 else D.parent/'.localseries'/'glass_ternary_hipt.json.gz'
if MM.exists():
    assert hashlib.sha256(MM.read_bytes()).hexdigest()=='4a4c60ef227891203570dbc3decb606649b877f6b75289afd4e78fe8e8095e63'
    with gzip.open(MM) as f:
        rows=json.load(f)['data']
else:
    rows=None
summary={}
for key,pat in {'FeTiNb':'SampleB2_??_master','CoTiZr':'SampleB2_?_24x','CoFeZr':'Sample?_master'}.items():
    cols=re.findall('[A-Z][a-z]?',key)
    result=[]
    paths=sorted(DATA.glob('CLEANED_'+pat+'*.csv'))
    assert len(paths)==3
    ref=[(r[0],r[-1]) for r in rows if r[1]==key] if rows else None
    errors=[]
    for path in paths:
        with path.open() as f:
            for i,r in enumerate(csv.DictReader(f,skipinitialspace=True),2):
                x=[float(r[k+('_adjusted' if key=='FeTiNb' else '')])*(1 if key=='CoFeZr' else 100) for k in cols]
                assert abs(sum(x)-100)<1e-4
                w=float(r.get('peak_width') or r.get('peak_width_max'))
                h=float(r.get('peak_width') or r.get('peak_width_min'))
                glass=int(w>0.57)
                assert int(h>0.57)==glass
                if ref:
                    formula,am=ref[len(result)]
                    assert re.findall('[A-Z][a-z]?',formula)==cols
                    err=max(abs(u-float(v)) for u,v in zip(x,re.findall('[0-9.]+',formula)))
                    errors.append(err)
                    assert err<=0.000501 and am==glass
                result.append([*x,w,h,glass,path.name,i])
    if ref: assert len(result)==len(ref)
    with (D/(key+'_scans.csv')).open('w',newline='',encoding='utf-8') as f:
        out=csv.writer(f)
        out.writerow(cols+['q_width_A_inv','q_width_min_A_inv','AM_above_0.57','source','line'])
        for r in result:
            out.writerow([*['%.8f'%v for v in r[:3]],*r[3:]])
    widths=[r[3] for r in result]
    summary[key]={'n':len(result),'n_unique':len({tuple(x[:3]) for x in result}),
                  'n_above_0.57':sum(w>0.57 for w in widths),'n_at_0.57':widths.count(.57),
                  'n_below_0.16':sum(w<0.16 for w in widths),'n_0.16_to_0.57_inclusive':sum(.16<=w<=.57 for w in widths),
                  'n_above_0.4':sum(w>0.4 for w in widths),'n_at_0.4':widths.count(.4),
                  'min_width_A_inv':min(widths),'max_width_A_inv':max(widths),
                  'first_maximum_at_percent':dict(zip(cols,result[widths.index(max(widths))][:3])),
                  'n_at_maximum':widths.count(max(widths)),
                  'n_checked_against_matminer':len(errors),
                  'max_error_at_percent':max(errors) if errors else None}
print(json.dumps(summary,indent=2))
(D/'summary_ren.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')

