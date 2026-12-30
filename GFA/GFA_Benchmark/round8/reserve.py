"""Stand-alone primary leads. Tested diameters and critical diameters use separate fields."""
from round8.strict import *
r=[]
def add(s,f,d=None,lim='',sample=None,msg='',src='',where=''):
 assert abs(sum(parse(f).values())-100)<.0001 and '-'.join(sorted(parse(f)))==s
 assert int(bool(d))+bool(lim)+bool(sample)==1
 flag=s in set((R/'mining/excluded.txt').read_text().splitlines())
 r.append([s,f,d,lim,sample,'да' if flag else 'нет',msg,src,where])
for v in pd.read_csv(R/'light/not_admitted.csv').itertuples():
 direct=v.kind=='author_maximum'
 add(v.system,v.formula,float(v.Dmm) if direct else None,'' if direct else v.Dmm.replace('>=','≥'),None,
 'В одном протоколе только три численных предела' if direct else 'Только достигнутый размер или граница',v.url,v.locator)
for v in pd.read_csv(R/'precious/PtAgP.tsv',sep='\t').itertuples():
 lim=v.Dmm[0]=='<'
 add('Ag-P-Pt',v.formula,None if lim else float(v.Dmm),v.Dmm.replace('.',',') if lim else '',None,
 'Четыре числа на серию. Уже было в седьмом раунде','https://patents.google.com/patent/US10161018B2/en',v.locators)
for v in pd.read_csv(R/'mining/withheld.csv').itertuples():
 s='-'.join(sorted(parse(v.formula)))
 msg='Только диаметр образца согласно примечанию 1' if 'Ni' in s else 'Кристаллы в стержне. Для Zn14 нижняя часть аморфна, середина и верх содержат кристаллы.'
 add(s,v.formula,None,'',v.tested_diameter_mm,msg,v.source,v.locator)
out=pd.DataFrame(r,columns=['Система','Состав, ат.%','Численный Dmax, мм','Граница, мм','Только размер образца, мм','Была в обучении или исключена','Причина недопуска','Ссылка','Локатор'])
assert len(out)==29 and out['Численный Dmax, мм'].notna().sum()==7
rus(out,'Резерв')

