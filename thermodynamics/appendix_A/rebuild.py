"""Повторная сборка. Python >=3.10, стандартная библиотека."""
from pathlib import Path
import re,math,json,csv,os,collections as co
os.chdir(Path(__file__).parent)
def load(n):return json.loads(Path('input',n+'.json').read_text(encoding='utf-8'))
def save(n,L):
 Path('data',n+'.json').write_text(json.dumps(L,indent=1,ensure_ascii=False,allow_nan=False),encoding='utf-8')
 with open(Path('data',n+'.csv'),'w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in L for k in r)));w.writeheader();w.writerows(L)
def num(x,n=7):return None if x is None else round(x,n)
def comp(s):return {a:float(x) for a,x in re.findall(r'([A-Z][a-z]?)([0-9.]+)',s)}
def fmt(x):return '  '.join(k+' '+('%0.7f'%v).rstrip('0').rstrip('.') for k,v in x.items())
def X2(s,x):a,b=s.split('-');return {a:1-x,b:x}
def refcode(k):return 'C%02d'%k if isinstance(k,int) else k
sources={refcode(int(a['id'])):(' '.join([a['authors'],a['title']+'.',a['journal']]),('https://doi.org/'+a['doi']) if a['doi'] else '') for a in load('articles')}
sources.update({
 'WS':('V. T. Witusiewicz, F. Sommer. Estimation of the excess entropy of mixing and the excess heat capacity of liquid alloys. J. Alloys Compd. 312 (2000) 228–237.','https://doi.org/10.1016/S0925-8388(00)01158-0'),
 'BK':('C. Bergman, K. L. Komarek. Heat capacity of liquid alloys. CALPHAD 9 (1985) 1–14.','https://doi.org/10.1016/0364-5916(85)90026-4'),
 'Gd':('D. S. Kanibolotsky, N. V. Golovataya, V. V. Lisnyak. Calorimetric study of liquid gadolinium-based alloys. J. Therm. Anal. Calorim. 76 (2004) 323–327.',''),
 'Sc':('G. Cacciamani et al. Thermodynamic measurements and assessment of the Al–Sc system. Intermetallics 7 (1999).',''),
 'Ti':('Ю. О. Есин, Н. П. Бобров, М. С. Петрушевский, П. В. Гельд. Концентрационная зависимость энтальпий образования расплавов титана с алюминием. ТВТ 13 (1975) № 1, 84–88.','https://www.mathnet.ru/rus/tvt8866'),
 'Bi':('R. Hultgren, R. L. Orr, P. D. Anderson, K. K. Kelley. Selected Values of Thermodynamic Properties of Metals and Alloys. Wiley, 1963. Ссылка [402], страницу не нашли.','')})
sources['C31']=(sources['C31'][0].replace('Rang','Kang'),sources['C31'][1])
app=load('app');A={r['idx']:r for r in app}
assert list(A)==list(range(279,863))
ch={};points=[];md=[];missing=[];calc=[];review=load('review');pure=load('pure')
PR='Таблица опыта';EV='Обработка авторов';EX='Экстраполяция';MC='Модель';SE='Вторичный источник';UN='Не подтверждено';RE='Замена серии';MA='Проверка состава';DEL='Исключить';DI='Оцифровка оригинала'
P1='1 · Повтор';P2='2 · Новая сетка';P3='3 · Проверить ячейку';P4='4 · Подтвердить источник';P5='5 · Уточнить состав';P6='6 · Дополнение';P7='7 · Только модель'
def core(code,s,t,x,h,src,loc,cat,note='',u=None,alt=None):
 src=refcode(src);a,b=sources[src]
 if x:assert set(s.split('-'))==set(x) and abs(sum(x.values())-1)<2e-9 and min(x.values())>=-1e-12,(code,x)
 z=dict(id=str(code),system=s,x=fmt(x) if x else '',T_K=t,H_kJ_mol=num(h,8),plusminus=u,kind=cat,source=src,location=loc,note=note,alternative=fmt(alt) if alt else '',citation=a,url=b)
 for j,k in enumerate(s.split('-'),1):
  z['el'+str(j)]=k;z['x'+str(j)]=num(x[k],10) if x else None
  if alt:z['end_x'+str(j)]=num(alt[k],10)
 return z
def prior(i):
 r=A[i]
 return dict(row=i,form_A=r['form'],sum_A=num(sum(comp(r['form']).values())),T_A=r['temp'],H_A=r['H'],H_project=num(r['H_project'],10),M_A=r['M'],G_A=r['G'],ref_A=r['old_ref'],T_file=r['T_file'],T_record=num(r['T_record'],4),G_rebuilt_minus_A=num(r['diff_rebuilt'],6),key=r['key'])
def queue(z,p,why,parent):
 assert z['x'] and z['T_K'] and min(z['x'+str(j)]for j in range(1,len(z['system'].split('-'))+1))>0
 md.append(dict(z,priority=p,why=why,parent=str(parent)))
def add(i,src,loc,kind,h=None,x=None,t=None,note='',u=None,alt=None,aux=None,block=None,need='',primary=True):
 r=A[i];s=r['system'];oldx=comp(r['form']);tm=r['T_file']
 z=core(i,s,t,x,h,src,loc,kind,note,u,alt)
 z.update(prior(i));z.update(H_secondary=aux,primary=primary)
 if x:
  z['dx_atpct']=num(100*max(abs(x[k]-oldx[k]) for k in x),6)
  z['dT_K']=num(t-tm,4)
 if h!=None:z['dH_vs_A']=num(h-r['H'],7)
 if block is None and x and h is not None and kind in (EV,PR,DI):
  dt=abs(t-tm)>.2
  dx=z['dx_atpct']>.0500001
  if dt or dx:
   block=P1;need=' и '.join(k for k,b in [('другая температура',dt),('изменён состав',dx)] if b)
  elif z['dx_atpct']>0 or abs(z['sum_A']-1)>1e-7:
   block=P3;need='В пределах 0,05 ат.%. Сопоставить Nᵢ по траектории с целевой ячейкой.'
 if block:
  queue(z,block,need,i)
 z['MD']=block or ('Стоп' if kind in (DEL,UN,SE,MA,EX) else ('См. новую сетку' if kind==RE else 'Без повтора'))
 if kind in (PR,EV,DI) and h is not None:points.append(dict(z,group='Строка приложения'))
 assert i not in ch
 ch[i]=z
def point(code,parent,s,t,x,h,src,loc,kind,p,why,note='',u=None,alt=None):
 z=core(code,s,t,x,h,src,loc,kind,note,u,alt)
 z.update(group=parent,MD=p or 'Стоп')
 if p:queue(z,p,why,parent)
 points.append(z)
def lack(i,id,ref,action,priority='2'):
 missing.append(dict(row=i,system=A[i]['system'],form_A=A[i]['form'],T_K=A[i]['temp'],H_A=A[i]['H'],key=id,priority=priority,reference=ref,task=action))
def replace(i,src,loc,note):
 add(i,src,loc,RE,note=note)
# Первичные двоичные таблицы и уравнения
for j,h in enumerate([-9.4,-17.6,-23.8,-29,-34.1,-37.6,-36.3,-28.3,-15.1]):
 i=282+j;ex=286<=i<=288
 add(i,'Gd','Табл. 1, xGd = %.1f. Уравнение для Al–Gd'%(0.9-.1*j),EX if ex else EV,h,X2('Al-Gd',(.9-.1*j)),1760,'В аннотации, методике и уравнении 1760 ± 5 К. В шапке табл. 1 температуры Al–Gd и Gd–Si переставлены. '+('Звёздочка в таблице. Только вне экспериментальной выборки.' if ex else 'Интегральное значение после обработки, указано ±2σ.'),[.5,.7,.9,1.1,None,None,None,1.6,.8][j],block=P7 if ex else None,need='Только при анализе экстраполяций при 1760 К.')
for i in range(307,331):
 x=comp(A[i]['form']);v=x['Sm'];h=v*(1-v)*sum(a*v**j for j,a in enumerate([-183.3,-222.8,-306.9,4073.9,-6184.5,2730.2]))
 add(i,16,'С. 47, коэффициенты aᵢ. Табл. 2, с. 43',MC,h,x,1500,'Значение модели при старом x по полиному из статьи. В исходной базе оцифрована кривая. В отдельной серии SM приведены 63 экспериментальные опоры.'+(' Интервал 0,1532 < xSm < 0,3721 без экспериментальных точек, переохлаждение.' if .1532<v<.3721 else ''))
for j,(t,v,h) in enumerate(load('Sm'),1):
 point('SM-%02d'%j,'307–330','Al-Sm',t,X2('Al-Sm',v),h,16,'С. 43, табл. 2, %s К, xSm = %s'%(t,v),PR,P2,'Экспериментальная изотерма вместо сглаженной кривой при 1500 К.','Взята колонка −ΔH с инверсией знака. Точки со Sn исключены.')
# Оцифровка по правой шкале рис. 3 в растровом представлении 866 × 1452.
for i,y in enumerate([877,816,759,712,673,674,700,749,860],331):
 x=comp(A[i]['form']);h=round((y-967)*10/98.6,1)
 add(i,'Ti','С. 86, рис. 3, ΔH, правая шкала',DI,h,x,2000,'Повторное считывание линии при xAl приложения. Ордината ≈ %s px, нуль 967 px, 98,6 px на 10 кДж/моль. Разрешение порядка 0,5–1 кДж/моль. В статье экстремум −30 при xAl = 0,53. Рисунок в Zhang (1997) ссылается на публикацию 1974 г. Тождество двух публикаций не предполагается.'%y)
for i in range(363,373):
 x=comp(A[i]['form']);v=x['Zr'];ex=v>.486
 add(i,13,'С. 395, полином для ΔH',EX if ex else EV,v*(1-v)*(-131.6-95.27*v+18.89*v**2+121.4*v**3),x,1963,'Область подгонки по тексту xZr ≤ 0,486. '+('При 0,502 полином экстраполируется, даже если у авторов есть табличное 0,50.' if ex else 'Интегральная энтальпия по регрессии при составе из приложения.'))
for j,(v,h) in enumerate(zip([.755,.660,.587,.490,.361,.304,.253,.184,.102],[-895,-1225,-1520,-1920,-2260,-2370,-2365,-1957,-1153])):
 add(373+j,34,'С. 516, табл. 1, Cu–Ga, 1150 °C',PR,h*.004184,X2('Cu-Ga',v),1423.15,'Исходное значение %s кал/г-атом × 0,004184. Для МД допустимо округление уставки до 1423 К.'%h)
for i,v,h in zip([382,383,384,385,386,387,388,390,391],[.9,.8,.7,.6,.5,.4,.3,.25,.2],[414,527,322,-222,-1038,-2297,-3272,-3381,-3125]):
 add(i,31,'С. 131, табл. 1, колонка 1229 К',PR,h/1000,X2('Cu-In',v),1229,'Kang и Castanet. Чистые жидкие компоненты. %s Дж/моль.'%h)
for i,v,h in zip([396,397,399,400,401,402,403],[.7016,.5044,.4512,.3324,.3154,.1749,.1028],[-14.44,-15.81,-16.10,-15.71,-15.65,-11.66,-6.44]):
 add(i,7,'Табл. V, колонка для Cu(l) + Zr(l), xZr = %s'%v,PR,h,X2('Cu-Zr',v),1373,'Принята поправка авторов для переохлаждённого Zr с ΔHпл ≈ 15,33 кДж/моль. Чувствительность к выбору опоры растёт с долей Zr. В МД проверить состояние жидкости.')
for i in range(421,432):
 x=comp(A[i]['form']);v=x['Zr'];t=1873
 h=v*(1-v)*(-130-7.45e4/t-3.89e7/t**2-464*v+6.43e4*v/t+1769*v*v-2047*v**3+811*v**4)
 assert abs(h-A[i]['H'])<.00501
 add(i,3,'Уравнение (6), T = 1873 К',EV,h,x,t,'Единая регрессия Witusiewicz и Sommer. Экспериментальные опоры при 1565 К собраны отдельно, серия NZ.')
for j,r in enumerate(load('NiZr1565'),1):
 bad=r['multiphase']
 point('NZ-%02d'%j,'421–431','Ni-Zr',1565,X2('Ni-Zr',r['xZr']),r['H'],3,'Табл. III, опыт %s, xZr = %s'%(r['run'],r['xZr']),DEL if bad else PR,None if bad else P6,'Дополнительный тест при экспериментальной температуре.','Многофазная точка со звёздочкой.' if bad else 'Взята напечатанная доля Zr. Отдельная серия, валидация исходной регрессии на этих же данных зависима.')
# Восстановление цепочек цитирования, где нет первичного численного подтверждения
WSrefs={17:'R. Hultgren et al. Selected Values of the Thermodynamic Properties of Binary Alloys. ASM, 1973',23:'R. Agarwal et al. Z. Metallkd. 86 (1995) 103',25:'F. Sommer. Heat capacity of liquid alloys. Thermodynamics of Alloy Formation, 1997, p. 99',26:'Z. Moser et al. Z. Metallkd. 79 (1988) 705',27:'K. V. Grigorovitch, A. S. Krylov. Thermochim. Acta 314 (1998) 255',28:'G. Schluckebier, B. Predel. Z. Metallkd. 71 (1980) 638',29:'E. Hayer et al. Z. Metallkd. 72 (1981) 109',30:'F. Sommer. Z. Metallkd. 87 (1996) 865',31:'E. Hayer, K. L. Komarek, R. Castanet. Z. Metallkd. 68 (1977) 688',32:'F. Sommer. Z. Metallkd. 70 (1979) 545',33:'F. Sommer. Z. Metallkd. 73 (1982) 77',34:'R. N. Singh, F. Sommer. Rep. Prog. Phys. 60 (1997) 57',35:'F. Sommer. J. Alloys Compd. 220 (1995) 174',36:'G. Schick, K. L. Komarek. Z. Metallkd. 65 (1974) 112',37:'F. Sommer. J. Non-Cryst. Solids 117/118 (1990) 505',38:'F. Sommer. Miner. Process. Extr. Metall. Rev. 9 (1992) 195',39:'K. Nagarajan, F. Sommer. J. Less-Common Met. 142 (1988) 319',41:'C. J. Rosa et al. Z. Metallkd. 71 (1980) 320',42:'F. Sommer et al. Z. Metallkd. 73 (1982) 581',43:'R. N. Singh, F. Sommer. J. Phys. Condens. Matter 4 (1992) 5345',44:'F. Sommer, J.-J. Lee, B. Predel. Z. Metallkd. 71 (1980) 818',45:'I. Arpshofen et al. Z. Metallkd. 72 (1981) 776',46:'F. Sommer et al. Mater. Res. Bull. 18 (1983) 621',53:'V. Witusiewicz et al. Z. Metallkd. 91 (2000) 128',54:'А. Н. Шлапак, Е. А. Белобородова, Г. И. Баталин. Укр. хим. журн. 46 (1980) 209'}
BKrefs={2:'R. Beja. Thèse, Univ. de Provence, Marseille (1969)',4:'R. Castanet et al. Rev. Int. Hautes Tempér. et Réfract. (1970) 51',7:'F. E. Wittig, G. Keil. Z. Metallkd. 54, 576. Уточнить год по указателю',10:'J.-P. Bros, P. Leydet. J. Less-Common Met. 64 (1979) 31',16:WSrefs[17],31:'F. Sommer. Личное сообщение в BK, открытая публикация не указана',32:'F. Sommer. Z. Metallkd. (1980) 120',35:'O. J. Kleppa. J. Phys. Chem. 59 (1955) 354',55:'J.-P. Bros, R. Castanet, M. Laffitte. C. R. Acad. Sci. Paris 264 (1967) 1804',65:'K. Itagaki, A. Yazawa. Nippon Kinzoku Gakkaishi 39 (1975) 880',73:'H. Ruppersberg et al. J. de Phys. 41 (1980) C8-595',76:WSrefs[44],77:'I. Ishiguro, S. Tamaki. J. Phys. F (1981) L199',78:'P. Gray et al. Phys. Chem. Liquids (1980) 307',80:'O. J. Kleppa. J. Phys. Chem. (1955) 175',93:'A. Rais, N. E. Cusack, F. E. Neale. J. Phys. F 12 (1982) 1091',94:'F. Sommer. Z. Metallkd. 70 (1979) 359'}
# h(T0), T0, ΔCp, x1(H), x1(Cp), ссылки BK
anchors={279:(-7.95,950,11.1,.80,.80,[4]),280:(4.2,1077,0,.50,None,[7]),281:(.66,952,0,.50,None,[10]),343:(-8.33,1050,4.5,.30,.30,[31,32]),356:(-1.1,623,0,.52,None,[35]),359:(2.648,623,0,.5,None,[35]),394:(-5.925,1113,3.76,.80,.80,[2]),404:(1.11,423,0,.50,None,[55]),405:(-9.177,723,6.44,.55,.65,[93]),407:(-3.5,923,2.5,.55,.5,[65]),409:(-.197,700,0,.50,None,[16]),410:(-3.3,940,8.4,.5,.5,[73,94]),418:(-14.8,1073,10.4,.64,.65,[76]),419:(-11.7,753,4.2,.50,.50,[77,78]),432:(1.39,623,0,.50,None,[80]),435:(3.35,923,0,.4,None,[65])}
for i in range(279,436):
 if i in ch:continue
 r=A[i];s=r['system'];x=comp(r['form']);t=r['temp'];hp=r['H_project'];v=list(x.values())[1]
 if s in ['Al-Nd','Al-Sc','Bi-In']:
  src,loc,ref,note={'Al-Nd':(27,'С. 593, рис. 11, квадраты [76Zvi]','G. N. Zviadadze, L. A. Chkhikvadze, M. V. Kereselidze. Сообщ. АН Груз. ССР 81 (1976) 149','Квадраты при 1550 К. 1500 К в подписи относится к расчётным кривым. Не смешивать с треугольниками 1250 К.'),'Al-Sc':('Sc','Рис. 7, ссылка [18]','В. В. Литовский и др. Энтальпии образования жидких бинарных сплавов алюминия со скандием. Журн. физ. химии 60 (1986) № 9, с. 2310–2311','1600 °C = 1873,15 К. Проверить первичные концентрации и состояние жидкости.'),'Bi-In':('Bi','Страница отсутствует',sources['Bi'][0].split(' Ссылка')[0],'Есть только гладкая кривая в проекте. Проверить страницу сводки, далее проследить цепочку до калориметрии при 900 К.')}[s]
  opt=s!='Bi-In'
  add(i,src,loc,SE if opt else UN,x=x,t=t,note=note+' Вспомогательная H взята из проекта.',aux=num(hp,5) if opt else None,block=P4 if opt else None,need='Исправить T после сверки x по первой публикации.',primary=False)
  lack(i,s,ref,note,'1')
  if s=='Bi-In':lack(i,'Bi-In 1973',WSrefs[17],'Сопоставить оба издания и установить первичную ссылку для изотермы 900 К.','1')
  continue
 ws=[q for q in review if q['system']==s and q['T_K']==t and abs(q['x_second']-v)<1e-6]
 assert ws,(i,s)
 ref=ws[0]['review_ref'];aux=ws[0]['Hmix']
 if i in anchors:
  h,t0,cp,x1,xc,refs=anchors[i];y=num(h+cp*(t-t0)/1000)
  assert abs(y-hp)<.0001
  msg={356:'xBi = 0,52 для H, в приложении 0,50.',405:'xIn = 0,65 для ΔCp и 0,55 для H.',407:'WS даёт одновременно −3,5 и −9,1 при том же x и T. В BK −3,5 дано для xIn = 0,55. Второе значение подозрительно совпадает с In–Na.',418:'xMg = 0,64 для H и 0,65 для ΔCp. Из −14,9 при 1073 К и том же x получается −14,0992 при 1150 К.',410:'ΔCp заявлена для 800–900 К. Экстраполяция от 940 К.',394:'Нижняя граница ΔCp равна 1123 К, исходная H при 1113 К.',343:'ΔCp восходит к личному сообщению.',280:'Контролировать расслоение.'}.get(i,'')
  task='Сверить состав и температуру исходного значения H'+(' и диапазон ΔCp.' if t!=t0 else '.')+' '+msg
  for a in refs:lack(i,'BK '+str(a),BKrefs[a],task,'1' if i in [356,405,407,418] else '2')
  alt=' / '.join(str(q['Hmix']) for q in ws)
  note=('BK даёт %g кДж/моль при %d К. '%(h,t0))+('При ΔCp = %g Дж/(моль·К) получается %g. '%(cp,y) if t0!=t else '')+f'В WS {alt}. '+msg
  calc.append(dict(row=i,system=s,x1_A=1-v,x1_H=x1,x1_Cp=xc,H0=h,T0=t0,Cp=cp,T=t,H_calc=y,H_WS=alt,note=msg))
  add(i,'BK','Табл. 1, '+s+', ссылки '+', '.join(map(str,refs))+'. WS, табл. 2 [24]',UN if i in (356,405,407,418) else SE,x=x,t=t,note=note,aux=y,primary=False)
 else:
  assert abs(aux-hp)<.001,(i,hp,aux)
  msg='Воспроизведено по WS. Получить исходную таблицу ΔH и проверить, при каких x и T взяты H и ΔCp.'
  if i==389:
   msg='В табл. 1 Kang и Castanet нет 988 К. На рис. 1 приведены данные Beja при 988 К. Нужен оригинал диссертации.'
   lack(i,'BK 2',BKrefs[2],msg,'1')
  else:
   for j in map(int,re.findall(r'\d+',ref)):lack(i,'WS '+str(j),WSrefs[j],msg)
  add(i,'WS','Табл. 2, с. 233–234, '+s+' '+ref,SE,x=x,t=t,note=msg,aux=aux,primary=False)
# Серии, не допускающие сопоставления по порядку
for i in range(436,512):replace(i,2,'Рис. 2d → табл. 1 и 2','Использовать AN. Оцифрованный разрез не устанавливает номер опыта. Исключить многофазные состояния.')
for i in range(512,564):replace(i,1,'С. 707–708, табл. '+('3' if i<540 else '5'),'Использовать AC. В журнале 1450 К, в первичной таблице 1485 К. '+('Возможная бинарная граница.' if i in (512,540) else 'Не переносить старую МД.')+(' За пределом xAl = 0,394 выбранных серий табл. 5.' if i>=540 and comp(A[i]['form'])['Al']>.3945 else ''))
for i in range(796,840):replace(i,38,'Табл. 1, разрез B','В приложении Ni/(Ni+Sn) ≈ 0,14. Два опыта дают около 0,1517 и 0,1499. Использовать PN, без сопоставления по соседнему xZn.')
# Восстановление составов по последовательным навескам
balance=[]
starts={(3,1):[51.55,42.19,0],(3,2):[44.05,35.95,20.07],(5,1):[0,32.10,37.90],(5,2):[12.14,29.74,34.84]}
for r in load('W1998'):
 b,j,k=r['table'],r['series'],r['step']
 if k==1:n=dict(zip(['Al','Cu','Zr'],starts[b,j]))
 n[r['element']]+=r['amount_mmol']
 x={a:v/sum(n.values()) for a,v in n.items()};diff=x['Zr' if b==3 else 'Al']-r['x_print']
 ok=abs(diff)<=.0015 and min(x.values())>0
 code=f'AC-{b}.{j}.{k:02d}'
 msg='Состав после добавки. x по статье %g, разность по балансу %+.5f.'%(r['x_print'],diff)
 point(code,'512–539' if b==3 else '540–563','Al-Cu-Zr',1485,x,r['H'],1,f'Табл. {b}, старт {j}, шаг {k}',PR if ok else DEL if not min(x.values()) else MA,P2 if ok else None,'Заменить старую сетку при 1450 К. Контроль опор Al, Cu и Zr при 1485 К.',msg+(' Бинарная граница.' if not min(x.values()) else ' Проверить несогласованность, запуск отложить.' if not ok else ''))
 balance.append(dict(r,id=code,dx=diff,ok=ok))
links={(r['run'],r['step']):r['idx'] for r in load('link')}
for el,src,source,starts in [('Al',2,'W1999',[(84.264,0,0),(0,41.554,23.74),(0,48.405,27.56),(75.533,0,0),(0,22.726,40.206)]),('Cu',3,'W2000',[(76.033,0,0),(0,43.049,24.595),(39.45,20.47,11.71),(74.755,0,0),(0,29.278,32.970)])]:
 steps=co.Counter()
 for r in load(source):
  j=r['run'];steps[j]+=1;k=steps[j]
  if k==1:n=dict(zip([el,'Ni','Zr'],starts[j-1]))
  pre={a:v/sum(n.values()) for a,v in n.items()}
  n[r['element']]+=r['n'];end={a:v/sum(n.values()) for a,v in n.items()}
  x={a:(pre[a]+end[a])/2 for a in n}
  t=1565 if src==2 else (1566 if j==4 else 1568)
  tb=(('1' if j<=3 else '2') if src==2 else ('IV' if j<=3 else 'V'))
  h=r['H'];pr=r['x_print'];diff=x[el]-pr
  note='x%s = %g в статье, отклонение среднего %+.6f. Вторая координата в карточке соответствует концу добавки.'%(el,pr,diff)
  loc=f'Табл. {tb}, опыт {j}, шаг {k} ({r["element"]})'
  ok=not r.get('multiphase') and min(x.values())>0 and h!=None and h<=0 and abs(diff)<=.0015
  code=('AN' if src==2 else 'CN')+f'-{j}.{k:02d}'
  why='До запуска подтвердить координату интегральной ΔH. Выбрать одну из двух сеток и сравнить с числом атомов в старой ячейке.'
  balance.append(dict(r,id=code,step=k,dx=diff,ok=ok and not (src==3 and j==5),x_mid=fmt(x),x_end=fmt(end)))
  if src==2:
   point(code,'436–511','Al-Ni-Zr',t,x,h,2,loc,MA if ok else DEL,P5 if ok else None,why,note+('' if ok else ' '+('Многофазное состояние.' if r.get('multiphase') else 'Не тройная точка либо пропуск.')),alt=end)
  elif (j,k) in links:
   i=links[j,k]
   assert abs(A[i]['H']-h)<.006 or i==613
   assert abs(comp(A[i]['form'])['Cu']-pr)<.00011
   if i in (564,656):
    add(i,3,loc,DEL,h,x,t,'Фактически бинарная точка. '+note,alt=end)
   elif i==613:
    add(i,3,loc,UN,x=x,t=t,note='Напечатано +36,3 кДж/моль. У соседей отрицательные значения. Знак самостоятельно не исправлен.',alt=end,aux=h)
   elif j==5:
    add(i,3,loc,MA,h,x,t,'СТОП. Загрузка Ni 29,278 и Zr 32,970 ммоль противоречит разрезу 0,36/0,64. '+note,alt=end)
   else:
    assert ok
    add(i,3,loc,MA,h,x,t,note,alt=end,block=P5,need=why)
    points.append(dict(ch[i],group='564–701'))
steps=co.Counter()
for r in load('P2014'):
 b=r['series']
 if not b.startswith('B'):continue
 steps[b]+=1;j=steps[b];x={'Ni':1-r['Zn']-r['Sn'],'Sn':r['Sn'],'Zn':r['Zn']}
 assert .149<x['Ni']/(1-x['Zn'])<.153
 point(f'PN-{b}.{j:02d}','796–839','Ni-Sn-Zn',1073,x,r['H'],38,f'Табл. 1, {b}, добавка Zn № {j}',PR,P2,'Считать при напечатанных долях Zn и Sn, никель по балансу.','Весь разрез жидкий по § 4.1. '+('В заголовке второй загрузки B стоит nCo. Использован Ni по названию системы и балансу долей.' if b=='B2' else 'Первая загрузка B.'))
# Интегральные (не парциальные) столбцы на разрезах.
for i in range(702,778):
 r=A[i];x=comp(r['form']);src=51 if i<732 else 52 if i<761 else 53
 a,b,c={51:['Y','Al','Ga'],52:['Y','Ga','Ge'],53:['Al','Ge','Fe']}[src];v=x[a]
 sec=[q for q in load('sections') if q[0]==src and abs(q[1]-v)<.00001 and abs(q[2]*(1-v)-x[b])<=.00051]
 assert len(sec)==1,(i,sec)
 _,_,f,h,u=sec[0];xx={a:v,b:f*(1-v),c:(1-f)*(1-v)}
 loc='Табл. %s, x%s = %g, %s/(%s+%s) = %g'%('7' if src!=53 else '9' if f==.5 else '10',a,v,b,b,c,f)
 assert abs(r['H']-h)<.0051,(i,h,r['H'])
 add(i,src,loc,EV,h,xx,{51:1750,52:1760,53:1740}[src],'Табличная интегральная ΔH получена обработкой калориметрии. Доли восстановлены из отношения на разрезе. ± приведено как у авторов.',u)
for src,j,v,h,u,a,b in load('drops'):
 el,s,t={36:('Ag','Ag-Cu-Ga',1128),54:('In','Au-Ga-In',1223),55:('Li','Ag-Li-Sb',980)}[src]
 x={k:v if k==el else (1-v)/2 for k in s.split('-')}
 loc='Табл. 3, '+{36:'I',54:'II',55:'E'}[src]+', x%s = %g'%(el,v)
 assert abs(a-(1-v)/2)<.00051,(j,s,a,v)
 if src==55 and j==2:
  point('LS-03','860–862',s,t,x,h,55,loc,PR,P6,'Пропущенная точка до излома около xLi = 0,18.','В приложении отсутствует. Включать только в расширенную выборку.',u);continue
 i=778+j if src==36 else 840+j if src==54 else 860+j-(j==3)
 if i==840:
  add(i,54,loc,DEL,h,x,t,'Начало серии II, бинарная опора Au–Ga. Индий отсутствует. Исключить из тройной выборки.',u);continue
 note='По порядку в серии. ΔH переведена из Дж/моль. '+('Состав по интегральной колонке, xCu = xGa = %g напечатано с округлением. '%a if src==36 else 'Две оставшиеся доли равны по разрезу. ')
 if src==54:note+='Принята серия II по совпадению последовательности с оцифровкой. Табличное значение заменяет точку разреза, идентичность опыта не доказана.'
 if src==55:note+='Использованы xLi в конце добавки и интегральная ΔH. Край однофазной области около 0,18.'
 add(i,src,loc,PR,h,x,t,note,u)
assert set(ch)==set(A)
O=load('origrefs')
def checkcitation(z):
 i=z['row'];ref=z['ref_A']
 return {'[38]':'Здесь дана работа по Cu–Sn. Для Mg–Sn проверить WS [44].','[113]':'Оценка Hertz et al. Восстановлены числа Kang и Castanet, табл. 1.','[135]':'Источником для тройного разреза служит C36. В ссылке [135] указана бинарная система Cu–Ga.','[207]':'По оригиналу ТВТ четыре автора. Уточнить состав авторов и русское название.','[209]':('Ссылка соответствует C03.' if z['system'] in ['Ni-Zr','Cu-Ni-Zr'] else 'Здесь указана работа о Ni–Zr и Cu–Ni–Zr. Найденное значение взято из другой статьи WS, табл. 2. Уточнить первичный источник.'),'[232]':'Печатная публикация 36 (2015) 39–52. Онлайн в 2014 г.','[247]':'Указана тройная система. Для бинарной таблицы использовать Kanibolotsky et al., J. Therm. Anal. Calorim. (2004).','[271]':'Вторичная оценка Zhang. Для независимого прочтения использован оригинал 1975 г.','[396]':'Ошибочно указаны Gd и состав авторов. В оригинале изучали Y.','[399]':'Исправить страницы на 359–368.','[400]':'Сверить точное название по C54.','[401]':'Использовать заголовок оригинала C55.','[402]':'В списке 1963 г. Сводка 1973 г. представляет другое издание. Нужна страница.','[403]':'Список литературы исходного DOCX заканчивается позицией [402]. Восстановить ссылку.'}.get(ref,'')
for z in [*ch.values(),*points,*md]:
 if not z.get('row'): continue
 z['original_citation']=O[z['ref_A']] or 'Запись не найдена'
 z['citation_check']=checkcitation(z)
 if z['row']==760:
  z['note']+=' При Ga/(Ga+Ge) = 0,7 у авторов излом при xY ≈ 0,345. Исключить из основной однофазной выборки до проверки состояния.'
  z['MD']='Стоп'
 if z['row'] in (739,746,753):z['note']+=' Близость к излому αY, проверить однородность расплава.'
 if z['row'] in [406,407,408]:z['citation_check']+=' Сверить WS [41] и BK [65] по отдельности.'
 if z['system']=='Cu-Ni-Zr' and z['kind']==MA and z.get('MD')=='Стоп': z['note']+=' Не запускать серию 5 по любой из этих двух оценок.'
 if z['system']=='Al-Sm' and z.get('row'):z['MD']='См. новую сетку'
def use(z):
 if z.get('row')==760:return 'Фазовая граница'
 if z['kind']==PR:
  if z['system']=='Al-Cu-Zr':return 'Проверка баланса'
  if z['id'].startswith(('NZ','LS')):return 'Дополнение'
  return 'Опыт'
 if z['kind']==EV:return 'Регрессия' if z['system'] in ('Ni-Zr','Co-Zr') else 'Обработка опыта'
 if z['kind']==DI:return 'График'
 if z['kind']==MA and z['MD']==P5:return 'Выбор координаты'
 return 'Вне выборки'
for z in [*ch.values(),*points]:z['use']=use(z)
main=[q for q in points if q['use'] in ['Опыт','Обработка опыта']]
assert len(main)==258
save('working_table',sorted(main,key=lambda q:(q['system'],q['T_K'],q['id'])))
print(co.Counter(q['use'] for q in points))
ch=[ch[i] for i in sorted(ch)]
assert set(a['row'] for a in missing)==set(z['row'] for z in ch if not z['primary'])
# Поиск ближайшей строки по составу только для диагностики. Отсутствует перенос H.
def diagnose(z):
 if z.get('row'):return
 def delta(i):
  x=comp(A[i]['form']);return max(abs(z['x'+str(k)]-x[a]) for k,a in enumerate(z['system'].split('-'),1))
 related=[i for i in A if A[i]['system']==z['system']]
 if z['system']=='Al-Cu-Zr':related=[i for i in related if (i<540)==z['id'].startswith('AC-3')]
 if z['system']=='Al-Ni-Zr':
  related=[i for i in related if (comp(A[i]['form'])['Ni']>comp(A[i]['form'])['Zr'])==(int(z['id'][3])<=3)]
 i=min(related,key=delta)
 z.update(nearest_A=i,dx_nearest_atpct=num(delta(i)*100,5),T_nearest_file=A[i]['T_file'])
for z in points+md:diagnose(z)
md.sort(key=lambda z:(z['priority'],z['system'],z['T_K'],z['id']))
assert len({z['id']for z in md})==len(md)
assert len(set(z['id'] for z in points))==len(points)
coords=co.defaultdict(list)
for z in md:coords[z['x'],z['T_K']].append(z['id'])
assert all(len(v)==1 for v in coords.values()),[v for v in coords.values() if len(v)>1]
targets=co.defaultdict(list)
for z in md:
 for a in z['system'].split('-'):targets[a,z['T_K']].append(z)
baseline=[]
for (el,t),ll in sorted(targets.items(),key=lambda kv:(kv[1][0]['priority'],kv[0][1],kv[0][0])):
 same=[f for f in pure if f['form']==el and abs(f['T_file']-t)<=.2]
 baseline.append(dict(system=el,T_K=t,priority=ll[0]['priority'],n=len(ll),groups=', '.join(sorted(set(z['system'] for z in ll))),status='Проверить запись' if same else 'Нет в журналах',keys=' / '.join(f['block']+' '+f['key'] for f in same),note='Проверить жидкое состояние, потенциал, ансамбль и усреднение. При непригодности повторить.' if same else 'Если запускается сплав, нужна отдельная жидкая опора. Проверить другие журналы перед запуском.'))
blocks=[]
for z in ch:
 if z['kind']==RE:
  src={'Al-Ni-Zr':'AN','Al-Cu-Zr':'AC','Ni-Sn-Zn':'PN'}[z['system']]
  cc=[p for p in points if p['id'].startswith(src+'-') and p.get('MD')!='Стоп']
  if src=='AC':cc=[p for p in cc if (z['row']<540)==p['id'].startswith('AC-3')]
  if src=='AN':cc=[p for p in cc if (comp(z['form_A'])['Ni']>comp(z['form_A'])['Zr'])==(int(p['id'][3])<=3)]
  def dist(p):
   return 100*max(abs(p['x'+str(k)]-comp(z['form_A'])[a]) for k,a in enumerate(p['system'].split('-'),1))
  p=min(cc,key=dist);z.update(near_id=p['id'],near_dx_atpct=num(dist(p),5),near_H=p['H_kJ_mol'],near_T=p['T_K'],near_x=p['x'],near_minus_A=num(p['H_kJ_mol']-z['H_A'],5))
  blocks.append(z)
# Одна строка на требуемую позицию списка литературы
catalog=[]
for ref in dict.fromkeys(q['reference']for q in missing):
 g=[v for v in missing if v['reference']==ref]
 catalog.append(dict(priority=min(v['priority'] for v in g),key=' / '.join(dict.fromkeys(v['key']for v in g)),system=', '.join(sorted(set(v['system']for v in g))),rows=', '.join(map(str,sorted(set(v['row']for v in g)))),T_K=', '.join('%g'%t for t in sorted(set(v['T_K']for v in g))),reference=ref,task=' '.join(dict.fromkeys(v['task'].strip() for v in g))))
catalog.sort(key=lambda v:(v['priority'],v['system']))
points.sort(key=lambda p:(p['system'],p['T_K'],p['id']))
for k,L in [('appendix',ch),('source_points',points),('series_diagnostics',blocks),('md',md),('md_repeat', [v for v in md if v['priority']==P1]),('md_new',[v for v in md if v['priority']==P2]),('pure',baseline),('missing',missing),('bibliography',catalog),('Cp',calc),('balance',balance),('references',[dict(id=k,citation=v[0],url=v[1]) for k,v in sources.items()])]:
 save(k,L)
if __name__=='__main__':
 print('Строк',len(ch),'По первичным',sum(z['primary'] for z in ch),'Резерв',sum(not z['primary'] for z in ch),'Источники',len(catalog))
 print(co.Counter(z['kind'] for z in ch))
 for pr in (P1,P2,P3,P4,P5,P6,P7):
  g=[z for z in md if z['priority']==pr];print(pr,len(g),co.Counter(z['system'] for z in g))
 print('Чистые',[(q['system'],q['T_K']) for q in baseline if q['status']=='Нет в журналах' and q['priority'] in [P1,P2]])
 print('Серии',len(points),co.Counter(q['kind'] for q in points))
 print('Σx',co.Counter(z['system'] for z in ch if z['sum_A']!=1))
 print('Только изменение ΔH >0,005',co.Counter(z['system'] for z in ch if abs(z.get('dH_vs_A',0))>.00501))
