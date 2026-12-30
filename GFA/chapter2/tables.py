from pathlib import Path
import pandas as pd, json
base=Path(__file__).resolve().parent
data=base/'strategy'/'data'
def get(fname,audit=False):
    return pd.read_csv((base/'ch2_audit' if audit else base/'strategy'/'results')/(fname+'.csv'))
def sys(v):return str(v).replace('-','–')
def num(x,d=2):return (('%.'+str(d)+'f')%float(x)).replace('.',',').replace('-','−')
def atstr(x,d=2):return '/'.join(num(s,d) for s in x.split('/'))
T={}
def sett(name,widths,font,labels,rows):
    d=[labels.split('|')]+list(rows)
    assert all(len(r)==len(widths) for r in d)
    T[name]=(widths,font,d)
def records(df):return df.to_dict('records')
ni=get('theta_Ni')
sett('ni',[3.3,1.6,2.1,2.4,2.1,2.4,2.5],11.5,'Zr/Ni/Al, ат.%|D, мм|H|ΔGₘᵢₓ|P|Θ(Ni)|Θ(Al)',([r['at'],r['D']]+[num(r[t]) for t in ['H','G','P','theta_Ni','theta_Al']] for r in records(ni[ni['at'].str.endswith('/15')].sort_values('at'))))
sett('co',[2.1,1.6,2.0,2.1,2.1,2.2,2.1,2.4],11.5,'Zr, ат.%|D, мм|H|sσ|sс|P|Γ|Θ(Co)',([r.Zr,r.D,num(r.H),num(r.sigma,4),num(r.sc,4),num(r.P,3),num(r.gamma,4),num(r.theta,3)] for r in get('theta_Co').itertuples()))
ga=get('Gallego_Ni')
ga['pos']=ga.P_reported.rank().astype(int)
sett('ga',[2,3.4,2.3,3.1,2.4,1.8],11.5,'Точка|Zr/Ni/Al, ат.%|P [279]|P (расчёт)|∣ΔP∣|Ранг',([r.branch,r.reported,num(r.P_reported),num(r.P_calc,4),num(r.abs_err_P,4),r.pos] for r in ga.itertuples()))
cand=pd.read_csv(data/'candidates.csv').query('chosen==1')
m={'Gallego':'Гальего','Toop':'Туп','Kohler':'Колер'}
sett('old',[2.9,2.35,1.8,3.3,2.05,1.9,2.0],11.5,'Система|Модель|Точка|Состав, ат.%|P|Γ₁|Γ₂',([sys(r['system']),m[r['map']],r['branch'],r['at'],num(r['P']),num(r['gx'],3),num(r['gy'],3)] for r in records(cand)))
sett('dsc',[4.4,1.65,1.6,1.6,1.7,1.9,1.6,2.2],11,'Сплав|Работа|Tg, К|Tx, К|Tl, К|ΔTx, К|Trg|Индекс, %',[
['Sc₃₃Y₃₂Co₁₉Al₁₆','[391]',634,665,1048,31,'0,60','4,0'],
['Sc₂₀Y₃₆Co₂₀Al₂₄','[391]',646,753,1159,107,'0,56','1,0'],
['Sc₃₃Gd₃₂Co₁₉Al₁₆','[393]',601,633,1025,32,'0,59','4,3']])
spec=json.loads((data/'inputs.json').read_text())
H={frozenset(x.split('-')):v for x,v in spec['h_kJ_mol'].items()}
inp=[]
ranks=[]
roots=get('sector_roots').query('mode=="third" and rank<=2')
for s in spec['systems']:
    elems=s.split('-')
    inp.append([sys(s)]+[num(spec['r_pm'][i],1) for i in elems]+[num(H[frozenset((elems[i],elems[j]))],0) for i,j in [(0,1),(0,2),(1,2)]])
    r1,r2=records(roots[roots.system==s].sort_values('rank'))
    ranks.append([sys(s),atstr(r1['at']),num(r1['P']),atstr(r2['at']),num(r2['P'])])
sett('inputs',[3.4,2.25,2.25,2.25,2,2,2],11.5,'Система|r₁|r₂|r₃|h₁₂|h₁₃|h₂₃',inp)
sett('ranks',[2.7,4.9,1.95,4.9,1.95],11.5,'Система|Состав 1|P₍₁₎|Состав 2|P₍₂₎',ranks)
ser=get('series',True).query('method=="thirdd"').set_index('series')
refs=dict(zip('Ni290 Co306 Co303 Co304 ZrCuAl_IT2011 ZrCuAl_ZI2004 HfAl_fig HfCuAl_ZI2004 HfTi_fig F55 F60 Gd376 Gd377 Y370'.split(),'[290]|[306]|[303]|[304]|[408]*|[409]|[363]*|[409]|[362]*|[410]|[411]|[376]*|[377]*|[370, 386]'.split('|')))
sett('series',[2.7,2.5,1.1,1.4,4.6,2.22,2.0],11,'Система|Источник|n|Пар|Состав, ат.%|Dₘₐₓ, мм|d, ат.%',([sys(r.system),refs[k],r.n,r.pairs,r.leader.replace(';','\n').replace('.',','),('%g'%r.Dmax).replace('.',','),num(r.distance)] for k,r in ser.loc[list(refs)].iterrows()))
metric=get('metrics',True).set_index(['subset','method'])
names={'P':'Минимум P','Gallego':'Карты, Гальего','Toop':'Карты, Туп','A0':'Уравнения (2.4.5)','alpha':'W, pₖ = αₖ','third':'W, pₖ = 1/3'}
scores=[]
for k,r in metric.loc['all'].iterrows():
    scores.append([names[k if k=='P' else k[:-1]],2 if k.endswith('d') else 1,num(r.d),str(int(r.hits))+' из '+str(int(r.J)),num(r.C*100,1)])
sett('score',[5.15,2.7,2.75,3.4,2.2],11.5,'Метод|Составов|Среднее d,\nат.%|Серий с\nd ≤ 5 ат.%|C, %',scores)
filt=[]
for k,l in [('all','Все серии'),('noY','Без Y–Co–Al'),('n5','Не менее 5 точек'),('nofig','Без данных с графиков'),('noHfTiFig','Без серии [362]')]:
    a,b=[metric.loc[k,t] for t in ('Gallegod','thirdd')]
    filt.append([l,int(a.J),int(a.N),num(a.d)+' / '+num(b.d),f'{int(a.hits)} / {int(b.hits)}',num(a.C*100,1)+' / '+num(b.C*100,1)])
sett('filter',[4.75,1.6,1.95,2.9,2.35,2.9],11,'Состав выборки|Серий|Записей|Среднее d,\nат.%|d ≤ 5 ат.%|C, %',filt)
sts=[get(x+'_stress_summary').groupby(['change','scale'])[['kept_second','kept_pair']].sum() for x in ['alpha','third']]
sett('stress',[5.3,2.9,2.5,2.9,2.5],11,'Изменение|αₖ, ранг 2|αₖ, пара|1/3, ранг 2|1/3, пара',([l]+[i for tb in sts for i in tb.loc[k].tolist()] for k,l in [(('heat',1),'Энтальпии, ±1 кДж/моль'),(('heat',5),'Энтальпии, ±5 кДж/моль'),(('radius_pct',1),'Радиусы, ±1 %')]))
ex=get('external').query('mode=="third" and method=="rank12"').set_index('system')
sett('extra',[2.8,4.15,4.15,3.55,1.95],11,'Система|Состав 1, ат.%|Состав 2, ат.%|Опыт, ат.%|d, ат.%',([sys(k)]+[atstr(x,1) for x in r.proposals.split(' | ')]+[r.leader,num(r.d)] for k,r in ex.loc[['La-Co-Al','La-Ni-Al','La-Cu-Al','Y-Cu-Mg']].iterrows()))

if __name__=="__main__":
    folder=base/"tables"
    folder.mkdir(exist_ok=True)
    for i,(k,(w,f,rows)) in enumerate(T.items(),1):
        df=pd.DataFrame(rows[1:],columns=rows[0])
        df.to_csv(folder/("Table_2_%02d.csv"%i),index=False,sep=";",encoding="utf-8-sig")
    print("Exported 12 chapter tables.")
