from dataio import *
import argparse
T=L/'third'
D='https://doi.org/'
M11='https://github.com/YongChaoLiang/GMR-Net/tree/f2714bea876eae687f19a26cf46ad64e8b47ba42'
Z22='https://ars.els-cdn.com/content/image/1-s2.0-S0022309322004422-mmc1.csv'
LINKS=[
('Z22','T. Zhang et al. (2022)','10.1016/j.jnoncrysol.2022.121846','1-s2.0-S0022309322004422-main.pdf','2–4, 6–7',Z22),
('M11','J. He et al. (2026)','10.1016/j.jnoncrysol.2026.124254','1-s2.0-S0022309326003133-main.pdf','2–9, 14',M11),
('PHS','J. Bhatt et al. (2007)','10.1016/j.intermet.2006.10.018','1-s2.0-S0966979506002937-main.pdf','716–720',''),
('PHSS','B. Ramakrishna Rao et al. (2012)','10.1007/s12666-012-0215-9','ramakrishnarao2012.pdf','559–563',''),
('PHSS','S. Vincent et al. (2012)','10.1007/s12666-012-0209-7','vincent2012.pdf','827–831','')]
NOTES={
'Z22':('Z22_CNN Z22_all Z22_clip','code/z22/README.md','Контроль кодирования 10×10 и новая CNN на 5000 эпох. Восстановлено 1888 исходных строк. Оригинальные разбиение и веса отсутствуют.'),
'M11':('M11_NN M11_XGB','code/m11/README.md','Исходный граф и веса проверены, часть прогнозов расходится с архивом. Локальная сеть и XGBoost обучены раздельно. Старые веса вынесены в диагностику.'),
'PHS':('PHS PHS_Bhatt_gate PHS_Bhatt_Gallego PHS_Gallego PHS_Gallego_gate','code/physics/README.md','Восстановлены два варианта энтальпии Bhatt и энтропийные интервалы. Для систем R9 использованы проектные константы и расчётные теплоты.'),
'PHSS':('PHSS_Gallego negP','code/physics/README.md','Rao и Vincent. Направленные теплоты и ковалентные радиусы дают другой балл, чем −P в R9. Исходный −P сохранён.')}
REQUEST={
'Z22':('Zhang. Точные условия обучения','Индексы 1503/385, предобработка 1888 строк, масштаб долей, padding, pool, оптимизатор, скорость, инициализация и веса. Проверить неоднозначные формулы и табл. 1.','PDF и CSV получены. Повторно не нужны.',D+LINKS[0][2]),
'M11':('He. Версия данных и весов для таблицы 2','Коммит публикации, лучший checkpoint на каждый вариант и seed, версии CUDA и библиотек, правила построения остатка и разбиение по первоисточникам. Уточнить расхождения метрик.','PDF, S1–S6, код и доступные веса получены.',M11),
'PHS':('Bhatt. Данные для точной репликации','Таблицы направленных теплот, радиусов и неокруглённые исходные значения. Уточнить Zr45Cu49Al6 в табл. 1 и 3.','Статья есть. Нужно уточнение исходных чисел.',D+LINKS[2][2]),
'PHSS':('Rao и Vincent. Точные константы и единицы','Направленные теплоты, полный использованный справочник радиусов, пример Fe–Zr–B и уточнение расхождений в табл. 2 Rao.','Обе статьи уже есть. Параметры для R9 получены расчётом.',D+LINKS[3][2])}
def update(prior,out):
    from metrics import summary
    hist=read(out/'methods/history/matches.csv')
    write(out/'overlap.csv',hist)
    b=read(out/'by_series.csv').query("variant=='strict'")
    panels=[read(out/'panels.csv')]
    for name,tab in [('without_exact',hist[hist.kind=='exact']),('without_any',hist),('without_nonsynthetic',hist[~hist.synthetic.astype(bool)])]:
        left=b[~b.system.isin(tab.system)]
        if len(left):panels.append(summary(left).assign(panel=name))
    write(out/'sensitivity.csv',pd.concat(panels,ignore_index=True))
    cost=read(out/'methods/fields/cost.csv').assign(stage='physics_maps')
    fit=read(out/'methods/z22/fits.csv').drop_duplicates(['fit_key','seed'])
    write(out/'cost.csv',pd.concat([cost,fit[['model_id','fold','seed','epochs','seconds']].assign(stage='z22_fit')],ignore_index=True))
    for key in ['physics','m11','z22']:
        folder=out/'cards';folder.mkdir(exist_ok=True)
        shutil.copyfile(T/key/'README.md',folder/(key+'.md'))
    s=js(T/'papers/sources.json')
    write(out/'papers.csv',[dict(model_id=k,authors=a,doi=h,file=f,source_pages=loc,pages=s[f]['pages'],sha256=s[f]['sha256'],additional_url=url) for k,a,h,f,loc,url in LINKS])
    requests=read(prior/'downloads.csv')
    ward=requests.loc[requests.model_id=='D05'].copy();ward['priority']='1. Архив'
    author=pd.DataFrame([['Автор',k,*v]for k,v in REQUEST.items()],columns=requests.columns)
    more=requests[~requests.model_id.isin(['D05',*REQUEST])].copy()
    extra=pd.DataFrame([['2. Новый PDF','PHSS','Niessen et al. (1983). Model predictions for the enthalpy of formation of transition metal alloys II','Calphad 7, 51–70. Нужен PDF с полной таблицей теплот растворения в жидких сплавах и примечаниями к ней. Для проверки PHS и PHSS.','Ссылка 16 у Rao. DOI 10.1016/0364-5916(83)90030-5.',D+'10.1016/0364-5916(83)90030-5']],columns=requests.columns)
    write(out/'downloads.csv',pd.concat([ward,extra,author,more],ignore_index=True))
    shutil.copyfile(out/'downloads.csv',out/'missing_sources.csv')
    write(out/'download_first.csv',pd.concat([ward,extra],ignore_index=True))
    a=read(prior/'model_registry.tsv',sep='\t').fillna('')
    v=read(out/'summary.csv').query("variant=='strict'").set_index('model_id')
    for k,(keys,path,note)in NOTES.items():
        m=a.model_id==k
        a.loc[m,['implementation','confirmation','independence','points','predictors','evidence','result','missing']]=['adapted','partial','clear'if k in ('Z22','M11')else 'not_applicable',int(v.loc[keys.split()[0],'points']),keys,path,note,REQUEST[k][1]]
    write(out/'model_registry.tsv',a,'\t');write(out/'affected.tsv',a[a.model_id.isin(NOTES)],'\t')
    # Preserve the four prior entries separately for an auditable status change.
    old=read(prior/'model_registry.tsv',sep='\t')
    write(out/'previous.tsv',old[old.model_id.isin(NOTES)],'\t')
    write(out/'access.csv',[
        dict(dataset='Z22',source=Z22,sha256=sha(T/'papers/1-s2.0-S0022309322004422-mmc1.csv'),use='historical_only'),
        dict(dataset='GMR-Net',source=M11,sha256=sha(T/'m11/GMR-Net.zip'),use='historical_and_architecture')])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--prior',type=P);p.add_argument('--out',type=P)
    a=p.parse_args();update(a.prior,a.out)
