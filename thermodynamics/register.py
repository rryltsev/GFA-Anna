from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
C=P/'CALPHAD'
a=pd.read_csv(P/'output/references.csv')
main=set(pd.read_csv(C/'inputs.csv').system);r=[]
for (block,sy),b in a[a.idx>278].groupby(['block','sys']):
 priority='I' if sy in ('Cu-Zr','Co-Zr','Ni-Zr','Al-Ti','Bi-In','Al-Sm','Al-Cu-Zr','Al-Ni-Zr','Cu-Ni-Zr','In-Sb') else ('II' if sy in main|{'Ag-Cu-Ga','Ni-Sn-Zn'} else 'III')
 pilot='бинарный расчёт' if sy in main else ('только C2' if sy in ('Al-Cu-Zr','Al-Ni-Zr','Cu-Ni-Zr') else 'предстоит поиск или проверка')
 r.append((priority,block,sy,len(b),int(b.flag.notna().sum()),' '.join(str(x) for x in sorted(set(b.temp))),' '.join(str(x) for x in b.idx),' '.join(sorted(set(b.ref.astype(str)))),pilot,'проверить источники и включение в оптимизацию' if sy in main else ('найти полное тройное описание' if block=='TERN' else 'найти параметры LIQUID и первичные источники')))
d=pd.DataFrame(r,columns='priority block system n flagged nominal_T_K appendix_ids references pilot action'.split())
assert len(d)==55 and d.n.sum()==584
d.sort_values(['priority','block','system']).to_csv(C/'systems.csv',index=False)
