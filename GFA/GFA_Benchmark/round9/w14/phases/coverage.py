"""Build a strict-system evidence registry. No estimators or metric modules."""
from read_lai import D, save, hash_file
from audit_lai import rows, BASE
from itertools import combinations
from collections import defaultdict,Counter
from math import isclose
from pathlib import Path
import re,csv,json
R8=BASE/'round8'
systems=sorted({r['system'] for r in rows(R8/'observations.csv')})
assert systems==['Ag-Mg-Yb','Al-C-La','Al-Co-Ho','B-Co-W','Ca-Mg-Pd','Ce-Cu-Ga','Cu-Mg-Yb','Mg-Pd-Yb','Mg-Yb-Zn']
A,L,H,B,P,C,U,Y,Z=systems
W=lambda j,k:'../../w%02d/phase/'%j+k
def registry():
    ev={}
    def add(id,sys,kind,cond,temp,by,doi,locator,local,stage,note,url=''):
        if not url:
            assert doi.startswith('10.')
            url='https://doi.org/'+doi
        assert id not in ev and sys in systems and url.startswith('https://') and (D/local).is_file(),(id,sys,local)
        if isinstance(temp,tuple):
            v,unit=temp
            assert unit in ('C','K')
            c=round(v-273.15,5) if unit=='K' else v
            k=round(v+273.15,5) if unit=='C' else v
        else:
            assert not temp
            v=unit=c=k=''
        ev[id]=[id,sys,kind,cond,v,unit,c,k,by,doi,url,locator,local,hash_file(D/local),stage,note]
    for sys,fig,data in [(A,'b','YbMgAg'),(P,'c','CaMgPd'),(Y,'d','YbMgPd')]:
        pre=sys.split('-')[0]
        add(pre+'L',sys,'liquidus_projection','varying',None,'Laws et al. 2017','10.1038/s41598-017-03643-7',
            'p.2 Results and Analysis, p.3 Fig.1'+fig,'laws_p3.png','pdf','Магниевый угол. Ликвидус реконструирован по ДСК и бинарным данным, красные маркеры означают исследованные сплавы.')
        add(pre+'F',sys,'structure','anneal',(1023,'K'),'Fornasini et al. 2002','10.1361/105497102770332216',
            'pp.57–60 abstract',W(4,'pan_o.json'),'abstract',data+' типа TiNiSi. Выдержка отдельного образца.')
        add(pre+'K',sys,'structure','not_established',None,'Kersting et al. 2012','10.1515/znb-2012-0111',
            'pp.61–69 abstract',W(4,'pd4_o.json'),'abstract',{A:'Yb4AgMg, порошковая дифракция.',Y:'Yb4PdMg, монокристаллическая дифракция.',P:'Ca4MgPd, порошковая дифракция.'}[sys])
    add('Ag1',A,'structure','not_established',None,'Fickenscher & Pöttgen 2001','10.1006/jssc.2001.9268',
        'p.69, COD 1509576, atomic sites',W(4,'codm1509576.cif'),'CIF','YbAg1.053(8)Mg0.947(8), уточнение номинала 1:1:1.','https://www.crystallography.net/cod/1509576.html')
    add('Ag2',A,'structure','not_established',None,'Reimann et al. 2022','10.1515/zkri-2022-0048',
        'pp.417–427 abstract',W(4,'ag_o.json'),'abstract','Yb3Ag3.73(1)Mg12.27(1), уточнение одиночной структуры.')
    add('Mg1',Y,'structure','not_established',None,'Kraft et al. 2003','10.1016/S0966-9795(02)00189-9',
        'pp.111–118, COD 1536953',W(4,'codm1536953.cif'),'CIF','MgPdYb, три заполненные позиции 4c. Работа не подтверждает Yb2Pd2Mg.','https://www.crystallography.net/cod/1536953.html')
    add('Ca1',P,'structure','anneal',(873,'K'),'Johnscher et al. 2013','10.5560/znb.2013-2317',
        'pp.112–113,116, Tables 1–3',W(7,'z13hal_p4.png'),'pdf','Ca0.94Mg2.06Pd, выдержка 30 ч при 873 K после 1273 K. Уточнение одного образца.')
    add('La1',L,'corner_reported','reported_isotherm',(572,'C'),'Adachi et al., citing Nasonov et al. 1988','10.1016/S0168-1273(05)80005-4',
        'p.126 §6.2, p.187 refs',W(8,'ad133.png'),'secondary','Частичные диаграммы вблизи Al. Авторы обзора не получили первичный текст. Температура по обзору, для La не проверена по оригиналу.')
    add('La2',L,'structure','not_established',None,'Roberts 1976','10.1063/1.555540',
        'p.595 Table 2, p.785 ref.1564',W(8,'nist16.png'),'secondary','Кубический карбид La3AlC. Независимая граница области гомогенности неизвестна.')
    add('La3',L,'bibliography','not_established',None,'Ternary Alloys 3 (1990), ISBN 9783527278886','',
        'contents p.1, entry at 498, next at 500','TAtoc3_p1.png','contents','С. 498–499. Из оглавления не следует наличие полного сечения.','https://d-nb.info/900849878/04#page=1')
    add('Ho1',H,'corner_figure','anneal',(600,'C'),'Verbovytskyy et al. 2018','10.1016/j.jallcom.2018.05.123',
        'pp.122–130 Fig.1 and abstract','../../phase/fig_gr1_lrg.jpg','figure_abstract','Ho, Ho2Al, Ho3Co, Ho12Co7 и три позиции в богатом Ho углу. Связь со значением отжига следует из аннотации. Нет полной подписи.','https://ars.els-cdn.com/content/image/1-s2.0-S0925838818318206-gr1_lrg.jpg')
    add('Ho2',H,'structure','diffraction',(293,'K'),'Pasturel et al. 2017','10.17632/pjk3gshszy.2',
        'Ho3Co4Al12 archive CIF, lines 265–272',W(5,'Ho3Co4Al12_archive.cif'),'CIF','Ho3Co4.11Al11.89. T измерения 293(2) K не является температурой равновесия.')
    add('Ho3',H,'bibliography','not_established',None,'Ternary Alloys 4 (1991), ISBN 9783527278893','',
        'contents p.2, entry at 198, next at 199','TAtoc4_p2.png','contents','С. 198. Полнота главы не устанавливается по оглавлению.','https://d-nb.info/910657580/04#page=2')
    add('Co1',B,'full_redraw','section',(1273,'K'),'Takagi 1998','10.2497/jjspm.45.507',
        'p.508 §3 Fig.1, p.514 ref.2','../../w13/maps/CoWB_2.png','pdf','Полный рисунок. W3CoB6 на схеме, W3CoB3 в таблице структур рядом. Обе репродукции имеют общий первоисточник Co3.')
    add('Co2',B,'full_redraw','section',(1273,'K'),'Bartsch 1994','',
        'p.204 Fig.1, p.207 ref.5','../../w13/maps/CoWB2_1.png','pdf','Одна линия происхождения с Co1. Надпись Liquidus вблизи W2Co21B6.','https://dl.ndl.go.jp/view/prepareDownload?contentNo=1&itemId=info%3Andljp%2Fpid%2F10472823#page=1')
    add('Co3',B,'section_parent','approximate',(1000,'C'),'Haschke et al. 1966','10.1007/BF00902597',
        'pp.1459–1468, esp. p.1466, German abstract last sentence','../../w13/maps/Has_o.json','abstract','Указано приблизительно 1000 °C. Исходные поля и опыты проверены только через воспроизведения.')
    add('Co4',B,'structure','not_established',None,'Jedlicka et al. 1969','10.1007/BF00900567',
        'pp.844–850, abstract and COD 1510898','../../w13/maps/1510898.cif','CIF_abstract','Структура W3CoB3, допускается избыток B. Совместное равновесие с W3CoB6 не доказано.')
    add('Co5',B,'binary_boundary','anneal',(1273,'K'),'Sato et al. 2005','10.2320/matertrans.46.1199',
        'p.1201 Table 1, Fig.2d','../../w13/maps/CoW05_p3.png','pdf','Конода на грани Co–W. По W 9.1 и 22.5 ат.% после 96 ч. Не тройные пределы.')
    add('Co6',B,'crystallization','as_cast',None,'Lai et al. 2020','10.1016/j.jnoncrysol.2020.120194',
        'p.4 discussion, p.5 Fig.4','lai_fig4.png','pdf','CoWB и неизвестные фазы в верхней части. Текст и подпись называют разные сплавы. Изотермического отжига нет.')
    add('Ce1',C,'partial_reported','reported_isotherm',(500,'C'),'Verbovytskyy & Gonçalves 2012, citing Shevchenko et al. 1987','10.30970/cma5.0216',
        'pp.129–130 Table 1, System column Ce; p.134 ref.4',W(2,'CMA216_2.png'),'secondary','Открытый треугольник в строке System соответствует 0–33.3 ат.% Ce. Первоисточник 1987 года не получен.','https://publications.lnu.edu.ua/chemetal/ejournal11/CMA0216.pdf#page=2')
    add('Ce2',C,'solid_solution','reported_range',(600,'C'),'Grin et al. 1990','10.1016/0022-5088(90)90352-K',
        'pp.371–377 abstract',W(12,'Grin90_o.json'),'abstract','CeCu_xGa_(4−x), x=0.4…1.7, фиксированная доля Ce 20 ат.%.')
    add('Ce3',C,'solid_solution','anneal',(800,'C'),'Przybylski et al. 2014','10.1016/j.jpcs.2014.07.001',
        'pp.1284–1288 Fig.2',W(12,'Ce14_2.jpg'),'figure_extract','Однофазные образцы CeCu_xGa_(4−x), x=0.2…1.4, отжиг две недели.')
    add('Ce4',C,'binary_structure','cooling_start',(900,'C'),'Jatsenko et al. 1990','10.1016/0022-5088(90)90383-U',
        'pp.229–235, abstract','../../w13/maps/Ce_yat90_o.json','abstract','При медленном охлаждении Ce4.8Ga3.2 даёт Ce3Ga2. Это бинарная точка, не замыкание тройного угла.')
    add('Cu1',U,'partial_figure','section',(400,'C'),'De Negri et al. 2008','10.1016/j.intermet.2008.08.004',
        'pp.1285–1291 Fig.1, title and abstract',W(3,'den1sm.jpg'),'figure_abstract','До 67 ат.% Cu в названии. Разрозненные отметки в медном углу не дают продолжения конод.','https://ars.els-cdn.com/content/image/1-s2.0-S0966979508001842-gr1.jpg')
    add('Cu2',U,'structure','anneal',(400,'C'),'Solokha et al. 2006','10.1016/j.jssc.2006.05.040',
        'p.3074 Table 1, p.3079 Table 7, Yb',W(3,'notes.md'),'prior_web_reading','YbCu9Mg2 после четырёх недель при 400 °C. Для этой точки Cu=75 ат.%. Отдельного рисунка страницы у нас нет.')
    add('Zn1',Z,'vertical_section','stable_eutectic',(390,'C'),'Kurtuldu & Bernet 2023','10.1016/j.jallcom.2023.168930',
        'Fig.3, §3.2, PDF pp.2,4','../../../round4/phases/mzy3.jpg','pdf','Основная линия Mg—Zn17Yb3, эвтектика Mg68.6Zn26.7Yb4.7. Рисунок во всём треугольнике не является тройной изотермой.')
    add('Zn2',Z,'structure','stable_eutectic',(390,'C'),'Kurtuldu et al. 2018','10.1073/pnas.1717941115',
        'pp.6124–6125, Figs.3C–D and 4A–B',W(6,'kur18s3_p3.png'),'pdf','Эвтектика 390±2 °C, аппроксимант Mg29Zn60Yb11.')
    add('Zn3',Z,'precipitate','quench_from',(723,'K'),'Matsushita et al. 2024','10.1016/j.mtcomm.2024.109883',
        'Fig.2b, Average',W(6,'mat24g2_lrg.jpg'),'figure_abstract','Выделения Mg75.2Yb18.0Zn6.9 после закалки, сумма 100.1. Равновесность не установлена.')
    add('Zn4',Z,'calculated','model',(590,'K'),'He et al. 2026','10.1016/j.intermet.2026.109639',
        'Fig.11a',W(6,'hep11_lrg.jpg'),'figure_abstract','Расчётная оболочка при 590 K. Для экспериментальной маски не пригодна.')
    assert {i[1] for i in ev.values()}==set(systems)
    save('evidence.csv','key system kind temp_role T_native unit T_C T_K citation doi source locator asset sha256 access note',sorted(ev.values(),key=lambda r:(r[1],r[0])))
    return ev

def coverage(ev):
    observations=rows(R8/'observations.csv')
    sites=[r for r in rows(D/'../../w13/phase_sites.csv') if r['mode']=='core']
    with (R8/'Системы.csv').open(encoding='utf-8-sig',newline='') as fh:
        r8={r['Система']:r for r in csv.DictReader(fh,delimiter=';')}
    assert set(r8)==set(systems) and len(observations)==120
    # Each group contributes one primary evidence entry. Other conditions are separate.
    sel={
      A:('AgL','structures_liquidus','Mg',.65,1.,'plot_window','Изотермы нет. Ликвидус магниевого угла и структуры.'),
      L:('La1','partial_secondary','Al',None,None,'unknown','Обзор сообщает угол Al. Для La неизвестны точные границы.'),
      H:('Ho1','partial_schematic','Ho',12/19,1.,'upper_bound','Обогащённая Ho схема. Внешняя граница по самой бедной Ho подписанной точке Ho12Co7.'),
      B:('Co1','full_redraw','',0.,1.,'full_triangle','Полная историческая схема. Две перерисовки связаны с одной работой.'),
      P:('CaL','structures_liquidus','Mg',.65,1.,'plot_window','Изотермы нет. Ликвидус магниевого угла и отдельные образцы, включая Ca4MgPd.'),
      C:('Ce1','partial_secondary','Ce',0.,.333,'reported_window','Вторичный указатель на сечение 0–33,3 ат.% Ce. Первичный выпуск не прочитан.'),
      U:('Cu1','partial_image','Cu',0.,.67,'reported_window','В названии до 67 ат.% Cu. Медный угол не закрыт.'),
      Y:('MgL','structures_liquidus','Mg',.65,1.,'plot_window','Изотермы нет. Ликвидус магниевого угла и структуры.'),
      Z:('Zn1','vertical_and_structures','Yb',0.,.15,'ray','Основной разрез Mg—Zn17Yb3, переменная T. Тройная оболочка при 590 K расчётная.')
    }
    aggregate=[]; details=[]; phase_rows=[]
    fields={'h15':'C H15 сечения','structural':'C H15 структуры','partial':'C H15 частичные'}
    for s in systems:
        row=r8[s]; sample=[v for v in observations if v['system']==s]
        n=len(sample)
        assert n==int(row['Чисел'])==len(set(v['formula'] for v in sample))
        assert all(v['low']==v['high'] and v['target_group']=='True' for v in sample)
        pairs=sum(float(u['Dmm'])!=float(v['Dmm']) for u,v in combinations(sample,2))
        assert pairs==int(row['Пар'])
        variants=[k for k,v in fields.items() if bool(row[v])]
        assert set(variants)=={q['branch'] for q in sites if q['system']==s}
        admission=int('h15' in variants)
        assert admission==int(s==B)
        for branch in variants:
            pp=[q for q in sites if q['system']==s and q['branch']==branch]
            xyz=[tuple(float(q[k]) for k in ['x1','x2','x3']) for q in pp]
            assert all(abs(sum(u)-1)<1.e-9 for u in xyz)
            assert len({tuple(round(v,8) for v in z) for z in xyz})==len(pp)
            nums=Counter(sum(u>1.e-10 for u in z) for z in xyz)
            assert nums[1]==3
            phase_rows.append([s,branch,len(pp),nums[1],nums[2],nums[3],row[fields[branch]].replace(',','.'),'../../w13/phase_sites.csv'])
        key,st,el,lo,hi,mode,decision=sel[s]
        assert ev[key][1]==s
        e=ev[key];t_role=e[3]
        tc,tk=e[6],e[7]
        sec=(tc,tk) if t_role in ('section','reported_isotherm') else ('','')
        # The area of axis band [lo,hi] relative to the composition simplex is
        # (1-lo)^2-(1-hi)^2. A straight section has zero area.
        area='' if lo is None else round(0 if mode=='ray' else (1-lo)**2-(1-hi)**2,9)
        incl=[];allvals=[]
        for r in sample:
            xx={k:float(r['x'+str(i)]) for i,k in enumerate(s.split('-'),1)}
            assert isclose(sum(xx.values()),1.,abs_tol=1.e-9)
            val=xx.get(el,'')
            if val!='':allvals.append(val)
            flag=''
            if mode=='full_triangle': flag=1
            elif mode=='ray':
                flag=int(abs(17*xx['Yb']-3*xx['Zn'])<1.e-8)
            elif lo is not None:flag=int(lo<=val<=hi)
            if flag!='':incl.append(flag)
            details.append([s,key,r['obs_id'],r['formula'],el,val,mode,flag])
        count='' if not incl else sum(incl)
        assert count=={A:7,L:'',H:0,B:17,P:9,C:0,U:28,Y:13,Z:0}[s]
        other='|'.join(sorted(k for k,v in ev.items() if v[1]==s and k!=key))
        aggregate.append([s,n,pairs,'|'.join(variants),admission,st,*sec,t_role,tc,tk,el,
            min(allvals,default=''),max(allvals,default=''),lo,hi,mode,area,count,key,e[9],e[10],e[11],other,decision])
    save('coverage.csv','system n pairs branch_r8 admitted_h15 status section_C section_K T_role reference_C reference_K element Dmax_min_x Dmax_max_x window_min_x window_max_x geometry area_fraction n_in_window evidence_id doi source locator other_evidence comment',aggregate)
    save('footprint.csv','system evidence_id obs_id formula element mole_fraction geometry in_window',details)
    save('branches.csv','system branch_r8 core_points vertices binary ternary R8_C inventory',phase_rows)
    assert len(details)==120 and len(phase_rows)==10
    print('Systems',len(systems),'empirical full',sum(r[4] for r in aggregate),'obs',len(details),'pairs',sum(k[2] for k in aggregate),'branches',len(phase_rows))
if __name__=='__main__':
    e=registry(); print('Sources:',len(e)); coverage(e)
