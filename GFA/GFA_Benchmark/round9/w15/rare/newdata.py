"""W15. Provenance for the Wu and Wang records, text-level evidence kept separate from image readings."""
from papers import *
from decimal import Decimal as Dec
import io
w09=base/'round9'
w07=w09/'w07/rare'
w14=w09/'w14'
r8=base/'round8'
def save(name,header,rows_,sep=','):
    s=io.StringIO(newline='')
    w=csv.writer(s,delimiter=sep)
    w.writerow(header.split(sep))
    w.writerows(rows_)
    p=P(name)
    expected=s.getvalue().encode('utf-8-sig')
    if '--save' in sys.argv:p.write_bytes(expected)
    else:assert p.read_bytes()==expected,name
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def norm(f):
    ps=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',f)
    assert ''.join(e+n for e,n in ps)==f and len(ps)==len(dict(ps))==3,f
    assert sum(Dec(n)for e,n in ps)==100 and min(Dec(n)for e,n in ps)>0
    return tuple(sorted((e,Dec(n))for e,n in ps))
def mask():
    a=set((r8/'mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines())
    b={r['system']for r in rows(r8/'observations.csv')}
    keys=rows(r8/'light/excluded.csv')
    assert len(a)==762 and len(b)==9 and len(keys)==772 and a|b|{'Ag-P-Pt'}=={r['system']for r in keys}
    old=rows(r8/'Резерв.csv',';')+rows(w14/'Ночной_резерв.csv',';')
    names={norm(q['Состав, ат.%'])for q in old}
    assert len(names)==len(old)==111
    return a,b,names
def wu():
    ix=obj('Wu16_index.json')
    assert len(ix)==4 and [p['page']for p in ix]==list(range(1267,1271))
    assert all('6f9a34577bc02d717d68bd2b5233a0268238e3ee' in p['url'] and p['url'].endswith(f'#page={j}') for j,p in enumerate(ix,1))
    t=ix[1]
    assert '3mm' in t['method_fragment'] and 'suction casting' in t['method_fragment']
    assert 'crystallization' in t['result_fragment']
    fig=t['fig2_order']; pos=t['reported_BMG']
    assert fig==['Sm48Al24Co28','Sm50Al25Co25','Sm52.2Al26.1Co21.7','Sm54.5Al27.3Co18.2']
    assert pos==fig[1:]
    temp={r[0]:r[1:]for r in ix[2]['T1']}
    assert set(temp)==set(pos)
    family={r['MSF_formula']:r for r in rows(w07/'family_37443050.csv')if r['MSF_formula']}
    assert set(family)==set(pos)
    both=[]
    for j,f in enumerate(fig,1):
        dt=norm(f)
        # Limiting case for the four printed coordinates. (Sm6Al3Co2)_(1-x) Co_x.
        atom=dict(dt)
        x=Dec(1)-atom['Sm']*11/600
        assert max(abs(atom['Al']-100*(1-x)*3/11),abs(atom['Co']-100*(x+(1-x)*2/11)))<Dec('.06')
        r=family.get(f)
        if r:
            values=temp[f]
            assert [r[k+'_K']for k in ('Tg','Tx','Tm','Tl')]==values[:4]
            assert r['example'] in ['1','4','5']
            compare=[r['example'],r['cast_nominal'],r['table_formula'],4]
            status='Пересечение с патентом. Отдельная отливка не доказана.'
        else:
            values=['']*7;compare=['']*4
            status='Вне трёх составов, для которых авторы сообщают стеклование. При монотонности условно <3 мм.'
        both.append([j,f,3,int(f in pos),*values,*compare,status,t['url']])
    save('Wu16_four.csv','Fig2_index,formula,sample_mm,in_BMG_list,Tg_K,Tx_K,Tm_K,Tl_K,Trg,gamma,activation_kJ_mol,patent_example,patent_cast,patent_table,matched_T_count,decision,index_url',both)
    return ['Al-Co-Sm',fig[0],'','<3','','Wu2007_MSF_Cu_suction_XRD',t['url'],
       'Wu и др. MSF 561–565 (2007), с. 1268, Experimental, подписи рис. 2 и следующий абзац. С. 1269, табл. 1.',
       'Дуговая плавка в Ar, небольшой избыток Sm, всасывание в медную форму Ø3 мм, XRD Cu Kα. В подписи состава и в обсуждении распознаны четыре номинала и три успешных, остальным авторы приписывают кристаллизацию. Условная верхняя граница при монотонности. Два чтения индексированного текста, без визуальной проверки пика. Авторский Dmax не указан.',
       '','https://doi.org/10.4028/www.scientific.net/MSF.561-565.1267']
def wang():
    q=obj('EX4_247.pdf.meta.json')
    assert sha('EX4_247.pdf')==q['sha256']
    with fitz.open('EX4_247.pdf')as d:
        pg=[' '.join(p.get_text().split())for p in d]
        assert len(pg)==12
        assert '10.1007/s11433-008-0053-2' in pg[0]
        assert 'suck-cast into a Cu mold' in pg[2] and 'cylindrical rods' in pg[2]
        assert 'Fe30Gd60Al10' in pg[6] and 'rods with diameters of 1' in pg[6]
        assert '1 mm Fe30Gd60Al10 rod' in pg[7] and 'nanocrystals with more' in pg[7]
    return ['Al-Fe-Gd','Fe30Gd60Al10','','','1','Wang2008_EX4_Cu_suction',q['source']+'#page=7',
        'Wang и др. Sci China Ser G 51 (2008), с. 338–339 §2. С. 343 рис. 3a,c и с. 344 первый абзац.',
        'Всасывание в медную форму в Ar. Показаны Ø1 и 2 мм, XRD Cu Kα. Для Ø1 мм авторы интерпретируют магнитные данные как признак нанокристаллов Gd в стеклянной матрице. Лишь при требовании отсутствия любых нанокристаллов и монотонности условно <1 мм. Однозначного отдельного пика на XRD Ø1 мм не установлено, авторский Dmax не приведён.',
        '','https://doi.org/10.1007/s11433-008-0053-2']
def abbr17():
    q=obj('oaire_17.json.meta.json')
    assert sha('oaire_17.json')==q['sha256']
    return ['Al-Co-Sm','Sm56Al22Co22','','','3','Wu2007_JUST_Cu_suction',q['source'],
        'Wu и др. J. Univ. Sci. Technol. Beijing 14 (2007), с. 50–53, реферат, предложения 1–2, четвёртый номинал.',
        'Стержни Ø3 мм, всасывание в медную форму. Авторы прямо относят Sm56Al22Co22 к четырём объёмным металлическим стёклам. Индивидуальная XRD и предельность диаметра не установлены. Остальные три номинала уже встречались.',
        '','https://doi.org/10.1016/S1005-8850(07)60108-X']
def fan():
    q=obj('oaire_88.json.meta.json')
    assert sha('oaire_88.json')==q['sha256']
    return ['Al-Fe-Sm','Sm70Fe20Al10','','<3','','Fan2000_die_cu_XRD',q['source'],
        'Fan и др. Acta Materialia (2000), реферат, предложение 4 про цилиндры. Рис. 2a, нижняя кривая, w13/independent/Fan_gr2.png.',
        'Литьё в медную форму. В цилиндре Ø3 × 50 мм смесь аморфной и кристаллической фаз. Пики на кривой XRD Sm70Fe20Al10. Условная верхняя граница при монотонности. Указанные в сводке Xu 0,1 мм к стержню не приписаны.',
        '4436#885=0.1','https://doi.org/10.1016/S1359-6454(00)00195-6']
def outputs():
    a,b,old=mask()
    new=[wu(),wang(),abbr17(),fan()]
    leads=rows(w09/'w12/leads.csv')
    for r in new:
        key=norm(r[1])
        assert '-'.join(x for x,d in key)==r[0] and r[0]not in a|b|{'Ag-P-Pt'} and key not in old
        assert len(r)==11 and sum(bool(z)for z in r[2:5])==1
        nk='|'.join(f'{x}={d/100:.8f}'for x,d in key)
        previous=[f"{z['source']}#{z['row']}={z['diameter']}"for z in leads if z['key']==nk]
        assert previous==([r[9]] if r[9] else []),previous
        old.add(key)
    assert len(old)==115
    header=(w14/'Резерв_14.csv').read_text(encoding='utf-8-sig').splitlines()[0]
    save('reserve.csv',header,new,';')
    print('4 candidates, 0 exact maxima, 2 conditional upper bounds, 2 samples. 3 Wu positives overlap prior patent.')
if __name__=='__main__':outputs()
