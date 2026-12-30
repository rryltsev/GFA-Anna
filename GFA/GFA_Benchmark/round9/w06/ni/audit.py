"""Standalone checks for w06/ni. Read all primary data locally."""
import csv, hashlib, json, re
from pathlib import Path as P
import pymupdf as fitz

def digest(p):
    return hashlib.sha256(P(p).read_bytes()).hexdigest()

def readcsv(p):
    with P(p).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def writecsv(p,header,data):
    with P(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split(','))
        w.writerows(data)

def page(d,num):
    return ' '.join(d[num-1].get_text().replace('\xad','').split())

article='PS23_DLR.pdf'
thesis='RuschelDNB.pdf'
fmask='../../../round8/mining/excluded.txt'
closed='../../w05/catalog/pairs_next.csv'
mask=set(P(fmask).read_text(encoding='utf-8-sig').splitlines())
blocked=set(json.loads(P('blocked.json').read_text(encoding='utf8')))
assert len(mask)==762 and mask<=blocked
assert not {'Ni-P-Ta','Ni-Ta-Ti'} & blocked
prior=readcsv(closed)
assert len(prior)==17
assert not any(r['formula']=='Ni59.2Ta38.8P2' for r in prior)
row='Ni59.2Ta38.8P2 989 1051 1627 1684 62 0.587 2'
formula,tg,tx,tm,tl,dt,trg,dc=row.split()
assert int(tx)-int(tg)==int(dt) and round(int(tg)/int(tl),3)==float(trg)
comp=re.findall(r'([A-Z][a-z]?)([0-9.]+)',formula)
system='-'.join(sorted(k for k,x in comp))
assert system=='Ni-P-Ta' and abs(sum(float(x) for k,x in comp)-100)<1e-9
with fitz.open(article) as a, fitz.open(thesis) as b:
    assert row in page(a,6) and row in page(b,141)
    assert 'critical diameter above 13 at% decreases down to 2 mm for '+formula in page(a,10)
    assert 'critical diameter decreases back to 2 mm for '+formula in page(b,147)
    assert 'minor crystallization' in page(b,241) and 'partial crystallization' in page(b,246)
    assert 'rod-shaped' in page(b,87)
    assert '118968' in page(b,296)
with fitz.open('MT4706.pdf') as c:
    assert 'critical rod diameter for formation of the glassy phase was below 1.0 mm' in page(c,2)
url='https://elib.dlr.de/201043/1/1-s2.0-S1359645423002999-main.pdf#page=6'
where='Ruschel et al., Acta Mater. 253 (2023) 118968, DOI 10.1016/j.actamat.2023.118968. pp.2–3 §§2.1–2.2, 3.1, p.6 Table 1 last row, p.7 Fig.5a (y=38.8), p.10 §4.'
msg='Критический диаметр по обычному XRD поперечного сечения. Стержни подтверждены диссертацией, с. 57, 78, 117. Для того же состава в отдельном исследовании структуры есть слабая кристаллизация (с. 211–212, рис. 7.8a), тождество образцов не установлено. В серии замены Nb на Ta только эта точка относится к Ni–Ta–P.'
reserve=[[system,formula,'exact',dc,url,where,msg,'Ruschel2023_suction_water_cooled_Cu_XRD_CuKa','PS23_DLR_6.png','round4/transition/notes.md|round9/catalog/README.md|10.22028/d291-46373']]
x=40
kwcomp={'Ni':60*.95, 'Ta':x*.95, 'Nb':(40-x)*.95, 'P':5}
assert sum(kwcomp.values())==100
kwf=''.join(k+('%g'%v) for k,v in kwcomp.items() if v)
assert kwf=='Ni57Ta38P5'
assert '-'.join(sorted(k for k,v in kwcomp.items() if v))==system
kwurl='https://www.sciencedirect.com/science/article/pii/S0921509300015872'
kwloc='Kawashima et al., Mater. Sci. Eng. A 304–306 (2001), pp. 753–757, DOI 10.1016/S0921-5093(00)01587-2. Fig. 2 top x=40, Figs. 5–6. Composition in 10.2320/matertrans.45.131 p. 131, ref. 8.'
kwmsg='Номинальный состав (Ni60Nb(40−x)Tax)0.95P5, x=40. Рис. 2, центральная часть стержня Ø2 мм, выраженные пики кристаллических фаз при Cu Kα. Рис. 5 даёт коррозию образца Ø1 мм без индивидуального подтверждения XRD. Общий предел 2 мм не присвоен составу.'
reserve.append([system,kwf,'sample','2',kwurl,kwloc,kwmsg,'Kawashima2001_Ar_Cu_mould_XRD_center','Kawa01_2.png',''])
assert all(P(r[-2]).is_file() for r in reserve)
writecsv('reserve.csv','system,formula,kind,Dmm,url,locator,note,protocol,asset,earlier_proxy',reserve)
writecsv('thermal.csv','system,formula,dc_mm,Tg_K,Tx_K,Tm_K,Tl_K,deltaTx_K,Trg,heat_rate_Ks,source,locator,thesis_source,thesis_locator',[[system,formula,dc,tg,tx,tm,tl,dt,trg,'.333','10.1016/j.actamat.2023.118968','p.6 Table 1 last row','10.22028/d291-46373','p.111 Table 4.4 last row']])
writecsv('system_only.csv','system,rod_bound_mm,ribbons_fig1_at_pct,doi,page,locator,reason',[
    ['Ni-Ta-Ti','<1','Ni60Ta(40-x)Tix x=10/15/20/25/30','10.2320/matertrans.47.2358',2359,'Section 3, right col., sentence before paragraph beginning We further examined','Individual rod compositions and patterns are unspecified. x values identify ternary melt-spun ribbons only.']])
print('Cross-check:',row,'article and thesis. Reserve:',len(reserve))
P('inputs.json').write_text(json.dumps({s:digest(s) for s in (article,thesis,'MT4706.pdf','Kawa01_2.gif','Kawa01_5.gif','Kawa01_6.gif','Kawa04.pdf',fmask,closed,'blocked.json')},indent=2),encoding='utf8')
