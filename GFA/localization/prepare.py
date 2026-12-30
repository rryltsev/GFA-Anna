"""Проверка входов и фиксация протокола до расчётов. Не вычисляет метрики."""
from common import BASE, digest, read_json, write_json, ELEMENTS, MG_DOI, RUNS
import datetime, sys, platform
from importlib.metadata import distributions
import forest
def register():
    files={}
    for line in (BASE/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
        expected,f=line.split('  ')
        assert digest(f)==expected,f
        files[f]=expected
    files['SHA256SUMS.txt']=digest('SHA256SUMS.txt')
    forest.get_data()
    assert digest('cache/mdf.parquet')==forest.DIGEST
    files['cache/mdf.parquet']=forest.DIGEST
    if (BASE/'protocol.json').exists():
        assert files==read_json('protocol.json')['inputs_sha256']
        return
    plan={
      'registered_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
      'design':'Задано GFA_Codex_plan.md. Ретроспективно. Контрольные примеры и наборы известны, настройки фиксированы. Без оптимизации по ответам.',
      'inputs_sha256':files, 'python':sys.version,'platform':platform.platform(),
      'packages':{p.name:p.version for p in distributions() if p.name},
      'parallel':'не более 8 рабочих процессов или потоков RF, BLAS/OpenMP 1, RF после завершения пула корней, CPU',
      'elements_abc':ELEMENTS,
      'series':{'Ni':'Li 36, Ni31 Z58→Zr58, 10 интервалов [0,5), Ni30 точно 5',
       'Co':'Yu 8, Al16. Wada 56/28/16, 18 мм отдельно, только d',
       'Cu':'Zhou 50/42/8, 18 мм. Ряд не подтверждён, только d',
       'Mg':f'Перенос, MDF только тройка Mg Cu Gd и {MG_DOI}, 11 различных, коническая форма'},
      'runs_table_divisions_strict':RUNS,
      'maps':'a,b,c>0, a+b+c=100, шаг 100/divisions, 4851 или 19701 узел. Использовать все глобальные оптимумы с равными весами.',
      'models':{
       'H':'min H0=4 sum(i<j) xi*xj*hij, x в долях, кДж/моль. Параметры data/constants.json',
       'P_HS':'min H0*sσ, sσ=ΔSσ/kB, model.entropy, ξ=0.64. Адаптация без окон',
       'P_HSS':'min P_HS*sc, sc=-sum(x ln x). Адаптация без окон',
       'Rc':'min bench.maps, G=H0−R sc T, Rc=2e−6 kB T² exp[G/(R·295 K)]/(a³η), K/s, без фильтра BMG. Takeuchi только чувствительность',
       'Theta':'Θ(H0) с d_ij=4hij, kohler. Γ=A/B=(xi ri−xk rk)/(xj rj−xk rk), xk=1−xi−xj, пары (i,j,k) по model.FAMILIES. ∂i(P_HSS Γ)=∂j(P_HSS/Γ)=0. Сверка с bench.candidates. Shindo только контроль Ni.',
       'published':'Все 6 табличных PHSS по возрастанию, основной Gallego 2, Toop отдельно. Только ранги 1,2 для плавок',
       'table':'Hmix и PHSS из tabulated_indices без пересчёта, только прямое ранжирование Ni,Co, Ni16 без коррекции',
       'medoid':'min суммы d до точек измеренной серии. Все равные центры. Только плавки',
       'random':'среднее d по всей сетке, плавки без возвращения. Полный перебор',
       'RF':{'url':forest.URL,'blocked':[list(t) for t in ELEMENTS.values()],'excluded_doi':sorted(forest.EXCLUDE),
        'filter':'совпадение множеств, strict — любое надмножество. Медиана повторов после фильтра. 998→845→825, strict 686. 45 нормированных атомных долей, max D, без термических измерений',
        'n_estimators':500,'max_features':'sqrt','bootstrap':False,'min_samples_leaf':1,'random_state':0,'n_jobs':8,'save_precision':'round(12) мм, ниже порога равенства'}},
      'roots':'linspace(.06,.88,n), n=10,20, xi+xj<.96. scipy root tol 1e−10 и локальное уточнение tol 1e−12 при улучшении. L2 по свободным долям ≤1e−5 для совпадений в семействе. x≥.001, |A|,|B|≥1e−10 нм, расстояния 100|A|/(ri+rk), 100|B|/(rj+rk). Конечность, нормы абсолютных и относительных производных ≤1e−6, обе кривизны положительны при h=2e−5 и 1e−5. Ровно 2 на семейство, совпадение наборов и порядка по P_HSS на обоих стартах. Иначе отказ без замены. Использовать 20.',
      'metrics':{'A':'min по максимумам D* значения d=0.5 sum |p-b| в ат.%, все ближайшие b, ошибки p-b. Основное сравнение по проекции на узлы по d. Также исходная точка. Среднее по трём Zr равновесное. Mg отдельно.',
       'B':'k=1,3. direct по индексу, Θ и медоид по d до исходного центра. center по d до глобального оптимума у всех. Выбор только из измеренных. Для каждого варианта D(k)=max выбранных, Hit@k=I[D(k)=D*], ΔD=D*−D(k). Границы математических ожиданий сохраняют открытые концы. Все равные центры, затем все сочетания на границе равновероятны. Случайный Hit=1−C(n−m,k)/C(n,k).',
       'ties':'|u−v| ≤ 1e−10 max(1,|v|), v — оптимум или пограничная оценка',
       'rank':'место по d среди 6, перебор 216 равновероятных вариантов независимо для Gallego и Toop, недостижимый выбор по ответам только ориентир',
       'decision':'Θ2(H0)−P_HSS по d. Аналогично 2−1, Gallego2 против остальных. <0 в среднем, не менее двух из трёх побед, знак среднего сохраняется fine и takeuchi. При отказе победителя не объявлять. Практическая польза требует снижения ΔD(1), ΔD(3) для устойчивости. Не смешивать источники. Без значимости по узлам.'},
      'order':'Контроль check.py, протокол, прогнозы и SHA-256, отдельное вычисление метрик, повтор evaluate и чистый запуск.'}
    write_json('protocol.json',plan)

if __name__=='__main__':
    register()
