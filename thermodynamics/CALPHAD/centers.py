"""Screen nominal compositions from Appendix A. No predictions from Deffrennes et al. are made here."""
from pathlib import Path
import re
import pandas as pd

here = Path(__file__).resolve().parent
raw = pd.read_csv(here.parent / 'input/appendix.csv')
rows = raw.loc[raw.idx > 435, ['idx','sys','form','temp','exp']].copy()
assert len(rows) == 427 and rows.idx.is_unique and rows.sys.nunique() == 10
def parse(row):
    fields = re.findall(r'([A-Z][a-z]?)([0-9.]+)', row.form)
    assert ''.join(i+v for i,v in fields) == row.form
    assert len(fields)==3 and sorted(row.sys.split('-')) == sorted(i for i,v in fields)
    xs = [float(v) for i,v in fields]
    assert min(xs) >= 0 and max(xs)<=1 and abs(sum(xs)-1)<.002
    return xs

xs = rows.apply(parse, axis=1)
rows['sum_x'] = xs.map(sum)
rows['d_inf'] = xs.map(lambda u: max(abs(v-1/3) for v in u))
rows['d_normalized'] = xs.map(lambda u: max(abs(v/sum(u)-1/3) for v in u))
pilot = pd.read_csv(here.parent/'output/ternary.csv')
assert len(pilot)==266 and pilot.idx.is_unique
rows = rows.merge(pilot[['idx','system','T','ref','C2']], on='idx',how='left',validate='1:1')
covered=rows.C2.notna()
assert covered.sum()==266
for src,tgt in [('sys','system'),('temp','T'),('exp','ref')]:
    assert (rows.loc[covered,src] == rows.loc[covered,tgt]).all()
rows=rows.drop(columns=['system','T','ref']).rename(columns={'C2':'pilot_C2'})
rows['pilot_e_C2']=rows.pilot_C2-rows.exp
summary=[]
for w in [25,50,100]:
    key='within_'+str(w)+'_permille'
    mask=rows.d_inf.le(w/1000+1e-12)
    assert mask.equals(rows.d_normalized.le(w/1000+1e-12))
    rows[key]=mask
    for group,subset in [('ALL',rows),('PILOT_Zr',rows[covered]),*list(rows.groupby('sys'))]:
        chosen=subset.loc[mask.loc[subset.index]]
        summary.append([w/1000,group,len(subset),len(chosen),chosen.sys.nunique(),
                        chosen.pilot_e_C2.count(),chosen.pilot_e_C2.mean()])
out=pd.DataFrame(summary,columns='window group n_total n_window n_systems n_pilot_C2 pilot_mean_e_C2'.split())
assert out.loc[out.group=='ALL','n_window'].tolist()==[4,20,53]
main=rows[covered & rows.within_50_permille]
assert len(main)==11 and set(main.sys)=={'Al-Cu-Zr'} and round(main.pilot_e_C2.mean(),2)==17.91
rows.to_csv(here/'D2_center_screen.csv',index=False,float_format='%.12g')
out.to_csv(here/'D2_center_summary.csv',index=False,float_format='%.12g')
print(out[out.group.isin(['ALL','PILOT_Zr'])].to_string(index=False))
