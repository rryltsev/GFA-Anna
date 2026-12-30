from dataio import *
D='https://doi.org/'
# Each line is also a separate row in the Excel download sheet.
NEEDS=[
('1. PDF','Z22','Zhang et al. (2022). Prediction of glass forming ability of bulk metallic glasses based on convolutional neural network','Полный PDF, рисунок с 10×10, порядок H–Fm, масштаб долей, контрольное кодирование и слои CNN. Приложения, если указаны у издателя.','Есть описание. Наличие отдельного SI не подтверждено.',D+'10.1016/j.jnoncrysol.2022.121846'),
('1. PDF','M11','He et al. (2026). Predicting glass-forming ability by fusing local topology and global compositional dependencies','Полный PDF. Нужны формулы близости и PMI, α и k, порядок обхода, параметры GATv2, Mamba и обучение на остатках.','Приложение S1–S6 уже есть. Нужен основной текст.',D+'10.1016/j.jnoncrysol.2026.124254'),
('2. Архив','D05','Ward et al. (2018). A machine learning approach for engineering bulk metallic glass alloys','Get the Data → Globus → publication_1106. Сохранить каталог целиком, в том числе training_data.json, скрипты, настройки WEKA, OQMD, классификатор и прогнозы, если они в архиве.','Вход через Globus. Статья и SI уже есть. DOI данных 10.18126/M2662X.','https://acdc.alcf.anl.gov/mdf/detail/pub_14_ward_machine_v1.2/'),
('3. PDF','PHS','Bhatt et al. (2007). Optimization of bulk metallic glass forming compositions in Zr–Cu–Al system by thermodynamic modeling','Полный PDF. Таблица парных энтальпий, параметры и пример вычисления PHS в Zr–Cu–Al.','Проверена аннотация. Для проверки формулы нужен текст.',D+'10.1016/j.intermet.2006.10.018'),
('3. PDF','PHSS','Ramakrishna Rao et al. (2012). Prediction of Glass Forming Ability Using Thermodynamic Parameters','Полный PDF. Определение энтальпии, энтропии, упаковки и единиц. Нужны таблицы и пример.','Проверено описание Springer.',D+'10.1007/s12666-012-0215-9'),
('3. PDF','PHSS','Vincent et al. (2012). Prediction of Bulk Metallic Glass Formation in Cu–Zr–Ag–Hf System by Thermodynamic and Topological Modeling','Полный PDF. Правила задания плотности упаковки и ограничений, исходный пример в Cu–Zr–Ag–Hf.','Вторая статья PHSS, отдельный DOI.',D+'10.1007/s12666-012-0209-7'),
('Автор','Z22','Сеть CNN и данные','Код генерации матрицы, вход и выход одной формулы, веса, база с DOI, разбиения и масштаб цели.','Если этого нет в статье или приложениях.',D+'10.1016/j.jnoncrysol.2022.121846'),
('Автор','M11','GMR-Net и корректор','Версия кода, 74 столбца корректора с единицами, невиданные пары и элементы, разбиения, веса и прогнозы до и после XGBoost.','Если этого нет в основном тексте. S1–S6 повторно не нужны.','https://www.sciencedirect.com/science/article/pii/S0022309326003133'),
('Автор','D20','Forrest & Greer. Исходная обученная сеть','Параметры окружения, список ID после дедупликации, маски и лог преобразования Dmax, штатные веса, нормировка и контрольная строка.','Статья, код, CSV и версии библиотек для проверки уже есть.','https://github.com/Robert-Forrest/GFA/tree/7fdda84cb3ba748ec24fc3069d7745d51c3c8409'),
('Автор','Z23','Zeng et al. Stack-Dmax','Код построения 56 позиций, исходные фолды, состояния, матрица ошибок шести регрессоров, веса и уточнение уравнения 2 против S3.','Статья и Appendix A/B уже есть.',D+'10.1016/j.jnoncrysol.2023.122693'),
('Автор','X21_R','Xiong et al. (2021). Cm или Cp','Подтверждение четвёртого признака таблицы 3, таблица констант и единиц, фолды 695 строк, seed, версия XGBoost.','Основной текст и приложения I, II уже есть.',D+'10.1016/j.commatsci.2021.110362'),
('Автор','M10','Zhao et al. Dmax-ProtoNet','Первичные DOI и независимая выборка, словарь и веса с Yb, версия sklearn, состав разбиения и параметры для RF.','Репозиторий, обе модели и разбиения есть. Нужны уточнения.','https://github.com/YongChaoLiang/Dmax-ProtoNet/tree/e71de357ce1efe391bbf695fc358a54f70268de4'),
('Автор','M08','Wang et al. CrabNet','Для проверки независимости mat2vec нужен перечень текстов предобучения и дат. Для локального HotCrab дополнительные файлы не нужны.','Исходники, one-hot и mat2vec есть.',D+'10.1038/s41524-021-00545-1'),
('Автор','X20_RF','Xiong et al. (2020). SFS-6','Строки до фильтрации, таблица Hmix, командная строка WEKA 3.8.3, состояние и исходные прогнозы для рис. 5.','Статья и S1, S2 уже есть.',D+'10.1016/j.matdes.2019.108378'),
('Автор','M13','Samavatian et al. CBNN','Таблицы парных энтальпий, метки классов, происхождение Ho55Al25Co20 в строке 7881.','SI1–SI3 и численные веса уже есть.',D+'10.1016/j.commatsci.2020.110025'),
('Автор','M05','Zhou et al.','Модели MATLAB ANN, GPR, SVR и RF, нормировка, штатные примеры ансамбля.','Матрица на 980 строк проверена.',D+'10.1038/s41524-021-00607-4'),
('Автор','M09','Gong et al.','Полная таблица 29 признаков, DOI строк, состояния ансамбля и нормировка.','Проверены исходники и пример Al–C–La.',D+'10.1103/PhysRevMaterials.8.055602'),
('Автор','DU22','Durdy et al.','Версии CBFV и маски для точной проверки Table S13.','SI и код уже есть.','https://github.com/lrcfmd/KernelisedLOCO-CV'),
('Автор','LMF15','Laws, Miracle & Ferry','Неокруглённые R*, бинарные ограничения и координаты областей рис. 2.','Статья и SI есть.',D+'10.1038/ncomms9123'),
('Автор','W14','Wang et al.','Объёмы, структурный вклад, фазовое ограничение и пример расчёта максимума в Al–Cu–Y.','Авторский максимум не воспроизведён.',D+'10.3390/met4040519'),
('Автор','G20','Gąbski et al.','Расширенная таблица отсутствующих элементов и пар. Сохранить версии исходных данных.','ParaCal уже есть. Пробелы в трёх системах R9.',D+'10.3390/e22030292'),
('Данные','KIM','Kiminami et al.','Проверенные фазовые сечения и молярные объёмы фаз.','На R9 только B–Co–W с полным сечением.',D+'10.2320/matertrans.MJ200745'),
('Данные','D07','Ghorbani et al.','Согласовать 714 и 715 строк, 13 признаков рис. 3a, индексы проверок, исходные измерения Tg, Tx, Tl и DOI.','Статья и код доступны. Требуются температуры тех же опытов.','https://github.com/aha079/GFA-predicting'),
('Данные','D08','Fan et al.','Реальный сценарий Blending для 712 строк Appendix B, индексы, DOI и температуры каждого опыта.','Приложения A и B есть. Открытый скрипт использует синтетические строки.','https://github.com/fanlangtao/Computational-Materials-Science---20251127'),
('Данные','M07','Schultz et al.','МД-траектории, потенциалы и соответствующие характеристические температуры.','В наличии таблица на 21 строку. Другой тип входа.','https://github.com/leschultz/Molecular-Dynamic-Characteristic-Temperatures-for-Predicting-Metallic-Glass-Forming-Ability'),
('Данные','D11','Palumbo et al.','Независимые серии Dmax со сплавами Fe в области применимости.','В текущей панели Fe отсутствует.','https://github.com/mauropalumbo75/ML_BMGs'),
('Данные','D21','Gong et al. Карты 45 систем','Численные сетки с координатами и версия модели. Это предсказания, не эксперимент.','Для отдельного сравнения карт.',D+'10.1088/1674-1056/ad8ec8')]
UPDATES={
'D20':('adapted','partial','D20_multi D20_single','39 признаков. Переобучение с дополнительными температурными метками и без них. Архив пересекается с R9, в локальное обучение его метки не входили.'),
'Z22':('unavailable','partial','','Есть описание 10×10 и H–Fm. Не установлен авторский порядок и кодирование. CTRL_CNN100 проверяет только собственный вариант.'),
'M11':('unavailable','partial','','Получены S1–S6. Рассчитаны поддержка PMI и 30 признаков S4 с проектными свойствами. CTRL_S4_RF не воспроизводит GMR-Net.'),
'M08':('adapted','partial','M08_CrabNet M08_mat2vec','HotCrab с one-hot заново обучен на Dmax. Вариант mat2vec вынесен в диагностику из-за неизвестного корпуса.'),
'M10':('adapted','reference_pass','M10_DPN M10_RF','Повторены авторские веса. Новый DPN со словарём, дополненным Yb. Проверка исходного RF частичная. Готовые веса учитываются отдельно.'),
'M12':('adapted','partial','M12_frac M12_phys5 M12_random5 M12_phys22 M12_random22 M12_random RF_base','Отдельные варианты RF на долях и на шести статистиках для 5 и 22 свойств. Регрессия по диаметру.'),
'Z23':('adapted','partial','Z23_stack Z23_KNN Z23_XGB Z23_DNN','Вложенная проверка и независимый повтор всех сеток. Оценены три компонента и корреляции ошибок на обучении.'),
'X21_R':('adapted','partial','X21_R X21_mix','Повторены условные оценки при D ≥ 5 мм. Cp вместо Cm. X21_mix добавляет нижнюю регрессию и использует вероятность X21_C.')}
def catalog(base,out):
    download=pd.DataFrame(NEEDS,columns='priority model_id item need access url'.split())
    write(out/'downloads.csv',download)
    quick=download.iloc[:6];write(out/'download_first.csv',quick)
    (out/'DOI.txt').write_text('\n'.join('10.18126/M2662X' if k=='D05'else url.removeprefix(D)for k,url in zip(quick.model_id,quick.url))+'\n',encoding='utf8')
    a=read(base/'model_registry.tsv',sep='\t').fillna('');z=read(out/'summary.csv').query("variant=='strict'").set_index('model_id')
    assert set(a.loc[a.priority==2,'model_id'])==set(UPDATES)
    for k,(impl,check,keys,note) in UPDATES.items():
        idx=a.index[a.model_id==k][0]
        vals=[impl,check,keys,note,int(z.loc[keys.split()[0],'points'])if keys else 0,'clear' if keys else 'unknown',' '.join(download.loc[download.model_id==k,'need'])]
        a.loc[idx,['implementation','confirmation','predictors','result','points','independence','missing']]=vals
        a.loc[idx,'evidence']={'D20':'code/d20/README.md','M08':'code/m08/README.md','M10':'code/m10/README.md',
            'Z22':'code/src/cnn_control.py','Z23':'methods/z23/replay.csv','M11':'methods/controls/PMI_support.csv',
            'X21_R':'methods/controls/x21_check.csv','M12':'methods/controls/random_table.csv'}[k]
    write(out/'model_registry.tsv',a,'\t')
    write(out/'queue2.tsv',a[a.priority==2],'\t')
    w=read(out/'predictions.csv');d=read(out/'labels.csv')
    unav=[]
    for k in ['Z22','M11']:
        for v in ['strict','blocked']:
            for t in d.itertuples():
                unav.append(dict(snapshot=w.snapshot.iat[0],variant=v,fold=t.system if v=='strict'else 'blocked',system=t.system,series=t.series_id,source_group=t.source_group,panel=t.panel,model_id=k,obs_id=t.obs_id,status='unavailable',reason=UPDATES[k][3]))
    write(out/'expected_predictions.csv',pd.concat([w,pd.DataFrame(unav)],ignore_index=True))
