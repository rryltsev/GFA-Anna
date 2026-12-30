"""Prepare typed, checked research tables for the local Excel export."""
from .results import *
destination=T.parent/'outputs/01a2bb4f-4ed9-7680-9f3a-28c2d497a258/GFA_Dmax_H15.xlsx'
work=P('../.gfa9_book_01a2bb4f')
def n(t):return float(num(t)) if t!='' else None
def link(url,label):
    assert url.startswith('https://') and '"'not in label+url and len(url)<255
    return {'url':url,'label':label}
def src(v):return link(v['Ссылка'],'Патент' if 'patent' in v['Ссылка'] else 'Рисунок' if 'els-cdn.com' in v['Ссылка'] else 'Статья')
def main(write=False):
    methods={
      'vacuum_cast_rods':'Вакуумное литьё стержней',
      'Cu_mold_rods_1-4mm_XRD':'Медная форма 1–4 мм, XRD',
      'injection_Cu_XRD':'Инжекция в медную форму, XRD',
      'Cu_mould_rod_XRD':'Медная форма, XRD',
      'diameter_XRD':'График Dc и XRD',
      'suction_cast_rods':'Литьё стержней всасыванием',
      'injection_Cu_XRD_representative':'Инжекция в медную форму, выборочный XRD'}
    flags={'ten':'10 мм или нижняя граница','rounding':'Сумма 100,1 ат.%','xrd':'Разные подписи к XRD','ho_range':'Ho = 50 ат.%','ho_all':'Ho < 55 ат.%','published':'Расхождение источников','patent':'Патент','boride':'Оговорка по B–Co–W'}
    sysdata=[];obs=[];reserve=[];phases=[];queue=[];caseset=[];admit=[]
    main_s=rc(W/'Системы.csv');samples=rc(W/'Dmax.csv');res=rc(W/'Резерв.csv');orders=rc(D/'finish/Очередь_09.csv')
    effect={(i['system'],i['method']):i for i in rows(V/'rational.csv')}
    for z in main_s:
        s=z['Система'];source=z['Первоисточник'];url='https://doi.org/'+source if source.startswith('10.')else z['Ссылка']
        cfg=[effect[s,m]for m in strict]
        sysdata.append([s,int(z['Составов']),int(z['Пар']),n(z['Мин., мм']),n(z['Макс., мм']),z['Допуск H15'],*(n(v[i])for i in ['C','Hit2']for v in cfg),n(cfg[0]['chance']),link(url,source.upper()if source.startswith('cn')else source),z['Составы с максимальным Dmax']])
    for v in samples:
        tag=v['Сценарии удаления'].split(', ')[0]
        obs.append([v['Система'],v['Состав, ат.%'],n(v['Dmax, мм']),*[n(v[f'x{i} (точно)'])for i in range(1,4)],methods[v['Метод']],src(v),v['Локатор'],flags.get(tag)if tag else None,v['Примечание'] or None,v['obs_id']])
    for v in res:
        typ='Приблизительно' if v['Приблизительный Dmax']=='да'else('Число'if v['Численный Dmax, мм']else 'Граница'if v['Граница, мм'] else 'Образец')
        reserve.append([v['Система'],v['Состав, ат.%'],typ,n(v['Численный Dmax, мм']),v['Граница, мм']or None,n(v['Только размер образца, мм']),v['Серия'],link(v['Ссылка'],'Источник'),v['Локатор'],v['Комментарий'],int(v['Этап'])])
    reserve.sort(key=lambda v:(v[0],v[6],v[1]))
    for v in rc(W/'Отбор.csv'):
        s,g,*vals,a=v.values()
        admit.append([s,g,*map(int,vals),a])
    st={'structures_liquidus':'Структуры и ликвидус','partial_secondary':'Вторичный источник','partial_schematic':'Схема угла Ho','full_redraw':'Полная перерисовка','partial_image':'Сечение до 67 ат.% Cu','vertical_and_structures':'Разрез и структуры'}
    phaseinfo={v['Система']:v for v in rc(T/'phases/H15.csv')}
    for v in rows(V/'phases/coverage.csv'):
        s=v['system'];h=effect[s,'H'];hf=effect.get((s,'h15_core'),{})
        info=phaseinfo[s]
        assert (info['Допуск H15']=='да')==bool(hf)
        phases.append([s,info['Допуск H15'],st[v['status']],n(v['section_K']),int(v['n']),int(v['pairs']),n(h['C']),n(hf.get('C','')),n(h['Hit2']),n(hf.get('Hit2','')),info['Охват'],link(info['Ссылка'],'Источник'),info['Локатор'],info['Результат ночных проверок'],info['Температура и смысл']])
    aux={(v['case'],v['method']):v for v in rows(V/'stress.csv')}
    for row in rc(V/'Варианты.csv'):
        code,label,*_=row.values()
        caption={'all':'Основная','no_patent':'Без патента Mg–Yb–Zn','ho_range':'Без двух составов с 50 ат.% Ho','ho_all':'Без шести составов с Ho < 55 ат.%','union':'Все исключения, Ho = 50 ат.%','union_no_patent':'Все исключения, Ho = 50 ат.%, без патента','combined':'Все исключения, Ho < 55 ат.%','combined_no_patent':'Все исключения, Ho < 55 ат.%, без патента'}.get(code,label)
        group=[aux[code,t]for t in strict];c=group[0]
        caseset.append([caption,*[int(c[k])for k in ('systems','sources','n','pairs')],*[n(v[k])for k in ['C','hit2']for v in group],n(c['random']),code])
    assert [x[-1]for x in caseset][:2]==['all','no_patent']
    for t in orders:
        queue.append([int(t['№']),t['Приоритет'],t['Ветка'],t['Система'],link(t['Ссылка'],t['DOI']),t['Статья'],t['Что проверить'],t['Добавлена']])
    interval=[]
    for v in rc(W/'Интервалы.csv'):
        a,b,c,d,e,f,g,h,i,j,k,*_=v.values()
        interval.append([a,b,c,d,e,int(f),n(i),n(j),n(k),int(h)])
    info=dict(systems=sysdata,obs=obs,reserve=reserve,articles=queue,phase=phases,cases=caseset,groups=admit,interval=interval)
    assert list(map(len,info.values()))==[9,120,86,86,9,13,57,48]
    if write:
        work.mkdir(exist_ok=True)
        (work/'typed.json').write_text(json.dumps(info,ensure_ascii=False),encoding='utf8')
    return info
if __name__=='__main__':main(True)
