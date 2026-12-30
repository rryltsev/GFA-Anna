"""Double reading of Matsushita et al. (2024) Fig. 2 in Mg, Yb, Zn order.
Unrounded data are not available. Normalize each row independently.
"""
from pathlib import Path
from decimal import Decimal as D, ROUND_HALF_UP
import csv
d=Path(__file__).resolve().parent
values=["74.9 18 7.1","74.7 18 7.3","74.3 19.1 6.6","76.8 16.9 6.4","75.2 18.0 6.9"]
parsed=[tuple(map(D,s.split())) for s in values]
mean=tuple(sum(col)/4 for col in zip(*parsed[:4]))
assert tuple(v.quantize(D('.1'),rounding=ROUND_HALF_UP) for v in mean)==parsed[-1]
assert sum(parsed[-1])==D('100.1') and sum(mean)==D('100.025')
print("Mean of rounded printed rows",mean)
with (d/'mat24.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f)
    w.writerow('system spectrum Mg Yb Zn sum_atpct formula x1 x2 x3 replace_formula source url figure_url'.split())
    for number,p in zip([1,2,3,4,'Average'],parsed):
        formula=''.join(e+str(v) for e,v in zip(['Mg','Yb','Zn'],p))
        w.writerow(['Mg-Yb-Zn',number,*p,sum(p),formula,*[float(v/sum(p)) for v in p],
            'Mg75Zn7Yb18','Matsushita et al. (2024), Fig. 2, table under panel b',
            'https://doi.org/10.1016/j.mtcomm.2024.109883','https://ars.els-cdn.com/content/image/1-s2.0-S2352492824018646-gr2.jpg'])
