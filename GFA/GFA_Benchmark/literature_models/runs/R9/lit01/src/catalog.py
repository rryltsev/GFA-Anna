from dataio import *
SPEC="""X20_SR|formula_verified|reference_pass|not_applicable|gamma1 gamma2 gamma3|Формулы 21–23 и рис. 6a, K из S1, h из проекта. Контроль энтропийного порядка.|Таблица исходных Hmix для всех пар и исходные регрессионные строки по экспериментам.
X20_RF|adapted|partial|clear|X20_RF|SFS-6. Локальный sklearn, диапазон 0,2–0,8, 100 деревьев.|Полная командная строка WEKA 3.8.3, исходные обучающие метки и прогнозы для рис. 5.
X21_C|recipe_refit|partial|clear|X21_C|Условная вероятность среди D ≥ 1 мм, параметры приложения II. Исходные данные пересекаются с R9.|Штатные индексы и seed разбиения 695 строк, таблица констант именно 2021 года.
X21_R|adapted|partial|clear|X21_R|Обучение при D ≥ 5 мм. Взято Cp, балл вне ветви не служит прогнозом размера.|Определение Cm из табл. 3 и таблица значений.
D05|unavailable|partial|unknown||Проверены статья и SI. Ветвь диаметра требует OQMD и выхода классификатора.|MDF M2662X, publication_1106, training_data.json и параметры WEKA AdditiveRegression.
DU22|recipe_refit|partial|clear|DU22_CompVec DU22_RP88 DU22_Magpie DU22_Oliynyk|CompVec и RP88 по рецепту. Два набора свойств адаптированы. Разбиение проекта.|Версии CBFV и исходных масок для полной сверки Table S13.
M13|author_weights|reference_pass|overlap|M13_author M13_author_project_h M13_CBNN M13_MLP|Прямой проход SI3. У исходных весов есть пересечения. Две локальные сети обучены отдельно.|Явная таблица парных энтальпий SI3, происхождение строки 7881, разметка классификатора.
M05|adapted|partial|clear|M05_RQGPR|Подмодель гауссовского процесса для ln D, 8 признаков. Независимое обучение.|Регрессионные объекты MATLAB ANN, GPR, SVR, RF, нормировка и штатные примеры ансамбля.
M09|adapted|partial|clear|M09_RF16 M09_RF16_pruned|Один RF на 16 признаках и сокращённое обучение. Исходный ансамбль отдельно для Al–C–La.|Таблицы всех 29 признаков для других составов, исходные DOI и состояния ансамбля.
PHS|adapted|partial|not_applicable|PHS|−Hm·sσ при ξ = 0,64.|Полный текст Bhatt и исходная таблица энтальпий, параметр упаковки.
PHSS|adapted|partial|not_applicable|negP|При общих константах совпадает с −P. Отдельной победой не считается.|Rao и Vincent, уравнения энтальпии, плотность упаковки и ограничения.
LMF15|adapted|partial|not_applicable|LMF15_mask LMF15_dev|Учтена геометрия Note 4. Исключения бинарных стёкол воспроизведены не полностью.|Неокруглённые R*, маски бинарных ограничений для девяти систем, рис. 2.
APE|adapted|reference_pass|not_applicable|APE_mean APE_cluster|Две адаптации matminer без подстановок. Проверены штатные примеры.|
W14|adapted|failed|not_applicable|W14_margin W14_negHam W14_gamma|Контроль максимума Al72Cu10Y18 не прошёл. Результат исследовательский.|Табличные объёмы и структурный вклад, код фазового ограничения для Al–Cu–Y.
G20|formula_verified|reference_pass|not_applicable|G20 G20_mask|−log10 Rc и отдельная маска isBMG. Проверен Pd40Ni40P20.|Полный авторский справочник для отсутствующих элементов и пар в системах без прогноза.
KIM|adapted|partial|not_applicable|KIM|Только полные фазы. Приближение объёмов кубами радиусов.|Молярные объёмы фаз, полные проверенные сечения остальных систем.
D20|unavailable|partial|unknown||Проверены данные, частично искусственные метки. Новый многозадачный расчёт не выполнен.|Зафиксированная версия cerebral, маски потерь, контрольные веса и независимая родословная меток.
Z22|unavailable|partial|unknown||Данные для точного кодирования не подтверждены.|Порядок 100 ячеек CNN, препроцессинг, SI, разбиения и пример кодирования.
Z23|adapted|partial|clear|Z23_stack|Стек с внутренними вневыборочными прогнозами. Формула 2 расходится с S3.|Авторский код, порядок и энкодер признаков, согласование формулы 2 с приложением.
M10|author_weights|reference_pass|overlap|M10_base M10_mixup|Две версии весов, 45 элементов. Yb отсутствует. Только диагностика.|Независимые веса, таблица с Yb и DOI первичных экспериментов.
M11|unavailable|partial|unknown||Проверено приложение. Воспроизведение графа не завершено.|Код построения PMI, физических рёбер и обучения Mamba с остатками.
M08|unavailable|partial|unknown||Проверены код CrabNet и эмбеддинги. Обучение на Dmax не выполнено.|Отдельное обучение архитектуры с контролем валидации по источникам и системам.
M12|adapted|partial|clear|M12_frac M12_random RF_base|Доли, реальные и фиксированные случайные свойства элементов на одинаковом RF.|
D07|unavailable|partial|unknown||После синтеза. Отбор RF-RFE по температурам.|Согласование 714 и 715 строк, сырой вход, 13 признаков рис. 3a, индексы проверок.
D08|unavailable|partial|unknown||После синтеза. Скрипт Blending использует синтетический пример.|Реальный протокол Appendix B, строки с DOI и Tg,Tx,Tl того же опыта.
M07|unavailable|partial|unknown||Молекулярная динамика не входит в исходный состав.|МД-траектории, потенциал и температурные признаки в протоколе Schultz.
D11|unavailable|partial|not_applicable||Специализация по Fe.|Строгие серии с железом, совместимые с областью модели.
M01|unavailable|partial|not_applicable||Классификация лент, отдельная задача.|
M02|unavailable|partial|not_applicable||Сохранённые предсказания Matbench на лентах.|
M03|unavailable|partial|not_applicable||Сохранённые предсказания Matbench на лентах.|
M04|unavailable|partial|unknown||Карточка классификатора лент.|Разбиения, нормировка и веса классификатора, отдельно от диаметра.
M06|unavailable|partial|not_applicable||Модель для плёнок.|
D04|unavailable|partial|not_applicable||Плёнки и депрессия ликвидуса.|
D21|unavailable|partial|not_applicable||Опубликованные карты прогнозов. Измерений Dmax не добавляют.|"""
def registry(c,out):
    dest=out/'cards';dest.mkdir(exist_ok=True)
    src=read(K/'models.tsv',sep='\t',keep_default_na=False)
    cfg={r.split('|')[0]:r.split('|')[1:] for r in SPEC.splitlines()}
    assert set(cfg)==set(src.model_id) and len(cfg)==34
    results=read(out/'summary.csv')
    extra=[];req=[];missing=[];labels=read(out/'labels.csv');notes={}
    for path in sorted((L/'assets').glob('*/*.md')):
        if path.name in ['sources.md','second.md','stress.md','other.md','funnel.md']:
            name=path.parent.name+'_'+path.name
            shutil.copyfile(path,dest/name);notes[name]=path.read_text(encoding='utf-8-sig')
    for t in src.itertuples():
        k=t.model_id;impl,check,ind,keys,note,need=cfg[k]
        u=results[results.model_id.isin(keys.split())]
        n=int(u.points.iloc[0]) if len(u)else 0
        if k=='M13':n=int(u[u.model_id=='M13_author'].points.iloc[0])
        if k=='M10':n=int(u[u.model_id=='M10_base'].points.iloc[0])
        if k=='G20':n=int(u[u.model_id=='G20'].points.iloc[0])
        refs=[f for f,s in notes.items()if k in s]
        if k in ['M05','M09','M13'] and 'extra_sources.md'not in refs:refs+=['extra_sources.md']
        meta=dict(model_id=k,implementation=impl,confirmation=check,independence=ind,points=n,predictors=keys,design='Laws17, Shamlaye17'if k in ['APE','LMF15']else '',evidence=' '.join(refs),result=note,missing=need)
        extra.append(meta)
        if need:req.append(dict(model_id=k,doi=t.doi,url=t.url,request=need,for_result=t.label))
        if impl=='unavailable':
            for z in labels.itertuples():missing.append(dict(snapshot=c['snapshot'],obs_id=z.obs_id,model_id=k,status='unavailable',reason=note))
        q=u[['variant','model_id','points','systems','C','hit2','mae']].round(6)
        md=f"# {k}. {t.label}\n\n[Первоисточник]({t.url})\n\n{note}\n\nРеализация {impl}. Проверка {check}. Независимость {ind}.\n\n{t.action}\n\n"
        if refs:md+='  '.join(f'[Разбор и параметры]({r})'for r in refs)+'\n\n'
        if len(q):md+=q.to_markdown(index=False)+'\n\nЧисла строк и ID каждого обучения приведены в fits.csv и отдельных таблицах M13_fits и z23_fits. Для фиксированных весов указаны исходные объёмы. Разбиения strict и blocked независимы от исходных весов.\n'
        if need:md+='\nДля завершения нужны дополнительные материалы. '+need+'\n'
        (dest/(k+'.md')).write_text(md,encoding='utf8')
    write(out/'model_registry.tsv',src.merge(pd.DataFrame(extra),on='model_id'),'\t');write(out/'missing_sources.csv',req)
    write(out/'unavailable.csv',missing)
    ref=read(out/'reference_checks.csv')
    x=js(out/'M13_replay.json')
    rows=[('M13','MSE SI3',.61589733,x['mse_all']),('M13','RMSE test SI3',3.77397,x['test']['rmse_mm']),('G20','Pd40Ni40P20 K/s',7.1,7.116249392)]
    rows+=[('M10',z.variant,z.r2_filename,z.r2_replay)for z in read(out/'m10_checks.csv').itertuples()]
    add=[dict(model=k,test=t,expected=e,observed=v,status='reference_pass')for k,t,e,v in rows]
    add.append(dict(model='W14',test='Al-Cu-Y peak',expected='Al72Cu10Y18',observed='Al32Cu27Y41',status='failed'))
    write(out/'reference_checks.csv',pd.concat([ref[~ref.model.isin(['M13','M10','W14','G20'])],pd.DataFrame(add)]))
    print('Registry',len(cfg),flush=True)
