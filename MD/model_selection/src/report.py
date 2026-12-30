"""Build the short report and a single-file HTML reader. All figures are local."""
from pathlib import Path
from html import escape
import re,base64,sys
import pandas as pd
from figures import names
P=Path('reports')
m='mat-pro-omat'
def num(x,n=3):
    return ('—' if pd.isna(x) else f'{x:.{n}f}'.replace('.',',').replace('-','−'))
def table(head,rows):
    row=lambda x:'| '+' | '.join(map(str,x))+' |'
    return '\n'.join([row(head),row(['---']+['---:']*(len(head)-1))]+[row(x) for x in rows])
def make():
    p=pd.read_csv('results/pilot_runs.csv')
    s=pd.read_csv('results/scores.csv').query("Z==0")
    f=s[(s.reference=='nomad/cu46zr46al8_all')].set_index(['model','subset'])
    def paired(k):
        a=f.loc[m,k]; b=f.loc['dpa',k]
        return [str(int(a.nframes)),num(a.mae,4),num(b.mae,4),num(a.p_mae_GPa),num(b.p_mae_GPa)]
    t1=table(['Снимки','Кадры','Сила HyFF','Сила DPA4','Давление HyFF','Давление DPA4'],[[l]+paired(k) for k,l in [('all','Весь нагрев'),('1300_100K','1300 ± 100 К'),('1600_100K','1600 ± 100 К')]])
    x=s.set_index(['reference','model','subset'])
    sets=[('ternary','all','Zr–Cu–Al, другие структуры'),('binary','unique_all','Пять бинарных систем'),('binary','unique_NiZr','Из них Ni–Zr'),('binary','unique_AlNi','Из них Al–Ni'),('binary','unique_AlZr','Из них Al–Zr')]
    t2=table(['Контроль по силам','Кадры','HyFF Mat-Pro-OMat','DPA4-Neo'],[[l,int(x.loc[(r,m,k),'nframes']),num(x.loc[(r,m,k),'mae'],4),num(x.loc[(r,'dpa',k),'mae'],4)] for r,k,l in sets])
    md=[]
    for tag,alloy in [('CuP2','Zr₄₅Cu₄₇Al₈'),('NiRef','Zr₆₀Ni₂₅Al₁₅')]:
        for model in (m,'dpa','mat-flash'):
            y=p[(p.tag==tag)&(p.model==model)]
            if y.empty and '--preview' in sys.argv:continue
            q=y.iloc[0]
            md.append([alloy,names[model],num(q.T_ASE_K,1),num(q.density),num(q.block_SE),num(q.err_percent,1),num(q.err_alt_percent,1)])
    t3=table(['Состав','Модель','T, К','ρ, г/см³','SE','Δ₁, %','Δ₂, %'],md)
    z=p[p.tag=='Ni50'].iloc[0]
    text=f"""# Выбор потенциала для Zr–Cu–Al и Zr–Ni–Al

**Для пилота по локальным деформациям рекомендую HyFF 1.5 Mat-Pro-OMat (`mat-pro-omat`).** В сравнении с DPA4-Neo-OMat24 ошибка компонент сил на опубликованных снимках Zr₄₆Cu₄₆Al₈ меньше на 35,8%, ошибка давления — на 30,5%. Важнее всего для задачи закрутки то, что Mat-Pro-OMat точнее передаёт проекции сил на локальные смещения и сохраняет зеркальную симметрию в расчётах FP32.

Уверенность в этом выборе выше для Zr–Cu–Al. Для Zr–Ni–Al вывод предварительный. Есть сравнение сил на бинарных парах и плотности на близком тройном составе. Эталонных сил непосредственно для жидких Ni_P1 и Ni_P2 не найдено.

## Сравнение пяти установленных вариантов

![Сопоставление моделей на общей выборке](comparison.png)

Сравниваются средние абсолютные ошибки по одним и тем же 24 кадрам. Показаны компоненты полных сил, проекции на единичное смещение центра и встречную закрутку двух пятиугольных поясов, а также конфигурационное давление. У HyFF Mat-Flash-OMat наименьшая ошибка давления, 0,087 ГПа. Однако ошибка силовой проекции на закрутку у него в 3,2 раза больше, чем у Mat-Pro-OMat. Для выбора модели использован приоритет локальных сил из раздела 4.1 ТЗ.

**Зеркальная симметрия.** После инверсии координат силы должны менять знак. На 24 кадрах максимальный остаток |F(X)+F(−X)| по компоненте у DPA4 достиг 0,0950 эВ/Å, у Mat-Pro-OMat в FP32 — 1,1·10⁻⁶ эВ/Å. Эффект DPA4 воспроизведён на исходном и на экспортированном вариантах. Это ограничивает применение этих весов DPA4 для сравнения левых и правых закруток.

## Проверка на всех доступных шагах четырёх траекторий

[Открытые расчёты VASP из NOMAD](https://doi.org/10.17172/NOMAD/2025.03.20-2) получены при быстром нагреве. Cu_P2 содержит на 1 ат. % больше Cu и на 1 ат. % меньше Zr. Ниже сравниваются HyFF Mat-Pro-OMat и DPA4-Neo. MAE компоненты силы дана в эВ/Å, MAE давления в ГПа.

{t1}

![Зависимость ошибки сил от шага AIMD](forces.png)

В каждом из 221 кадров средняя ошибка сил Mat-Pro-OMat меньше. Кадры сгруппированы по четырём исходным конфигурациям. У обеих моделей давление систематически ниже DFT. Выборка из 24 кадров входит в эти 221. Интервалы температур выделены по мгновенным значениям, без предположения о равновесии.

На 3458 пробах смещения центра MAE проекции составила 0,0337 против 0,0529 эВ/Å. На 1164 пробах закрутки — 0,0374 против 0,0554 эВ/Å. Преимущество сохраняется при изменении границ первой оболочки. Эти числа описывают проекции сил. Для утверждения о двух метастабильных состояниях потребуются стационарные траектории с подтверждёнными возвратами.

## Перенос на другие составы

MAE компоненты силы в эВ/Å по данным [Leimeroth и соавт.](https://zenodo.org/records/17318436) и [Song и соавт.](https://zenodo.org/records/10081677). В бинарной выборке исключены три повторных или почти совпадающих записи. Температура и агрегатное состояние этих дополнительных структур не установлены.

{t2}

## Плотность при 1300 К

Малая проба при нулевом внешнем давлении, 100 атомов, по одному старту. Плотность рассчитана за последние 6 пс из 10 пс. Приведена средняя температура ASE. SE — разброс среднего по шести блокам по 1 пс в г/см³. Два столбца Δ показывают относительное отклонение от двух ориентиров в указанном ниже порядке.

{t3}

* Для **Zr₄₅Cu₄₇Al₈** использованы 6,724 и 6,711 г/см³. Они рассчитаны по [атомной плотности на ликвидусе](https://link.aps.org/accepted/10.1103/PhysRevE.106.054150) и [тепловому расширению](https://doi.org/10.1063/1.4981011) для двух опубликованных температур ликвидуса.
* Для **Zr₆₀Ni₂₅Al₁₅** использованы 6,386 г/см³ из [измерений Jin и соавт.](https://www.cpsjournals.cn/article/doi/10.7498/aps.73.20232002) и 6,214 г/см³ по [данным Xue и соавт.](https://doi.org/10.1103/PhysRevResearch.4.043047) с поправкой на тепловое расширение. Это контрольный состав, ближайший к Ni_P1.

**По плотности обоих сплавов численно ближе DPA4.** На Cu_P2 разница между DPA4 и Mat-Pro-OMat составляет 0,015 г/см³, что сопоставимо с объединённой блочной ошибкой 0,015 г/см³. Обе модели занижают ориентир примерно на 2%. На Zr₆₀Ni₂₅Al₁₅ разница 0,006 г/см³ при объединённой ошибке 0,010 г/см³. Между первой и последней третями наблюдения энергия в никелевом сплаве снизилась на 27 мэВ/атом у DPA4 и на 24 мэВ/атом у Mat-Pro-OMat. SE не учитывает этот источник неопределённости. Надёжного преимущества одной из моделей по плотности установить не удалось.

Отдельно у DPA4 на бинарном Zr₅₀Ni₅₀ при 1665 К получены первые пики Zr–Zr, Zr–Ni, Ni–Ni на 3,254, 2,664 и 2,507 Å. [Нейтронная дифракция](https://www.degruyterbrill.com/document/doi/10.1515/pac-2018-0907/html) даёт 3,25, 2,68 и 2,52 Å с погрешностью ±0,02 Å. Плотность {num(z.density)} против 7,042 г/см³. Этот дополнительный расчёт выполнен только для DPA4 и не используется в сравнительном рейтинге.

## Что позволяет локальная машина

На RTX 3060 при 1000 атомах HyFF Mat-Pro-OMat в режиме fast дал 6,40 шага/с на Ni_P1 и 6,61 на Cu_P2 после прогрева. За 60 шагов в каждой пробе записано 720 000 байт xyz. При восстановлении из контрольной точки расхождение координат за следующий шаг не превышало 5,2·10⁻⁸ Å. У DPA4 при 1000 атомах измерено 4,94 шага/с на Ni_P1 и 4,78 на Cu_P2 на коротких пробах по 20 шагов. Режимы и продолжительность различались, эти значения годятся для планирования.

При 1 фс и скорости Mat-Pro-OMat из двух проб разработка по плану занимает ориентировочно 6,2–6,4 суток, вся матрица в 10,56 млн шагов — 18,5–19,1 суток непрерывного счёта. В оценку не включены дополнительные проверки, баростат, продления и постобработка. Режим fast применяет смешанную точность. На контрольных снимках коротких траекторий Mat-Pro-OMat максимальная разница компонент сил между fast и FP32 составила 0,00093 эВ/Å или меньше. При инверсии в fast остаток достиг 0,00040 эВ/Å. Для проверки малых эффектов лучше использовать FP32.

**Граница результата.** Подбор модели завершён. Основные истории r01–r06 не начаты. До допуска к ним остаются термостатированные ячейки в 400 атомов, сравнение двух NVE-ветвей по 5 пс при 1 и 0,5 фс, проверка структурных и динамических свойств всех четырёх составов и разрешения по времени. Выводов о наличии, отсутствии или времени жизни двух состояний пока нет.

[Методика и источники](method.md) · [Окружение и хеши](inventory.md) · [Воспроизведение](reproduce.md) · [Сводка ошибок](../results/scores.csv) · [Проекции сил](../results/modes.csv) · [Пробы MD](../results/pilot_runs.csv)
"""
    (P/'model_selection.md').write_text(text,encoding='utf-8')
    return text
def render(md):
    def inline(x):
        x=escape(x)
        x=re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',x)
        x=re.sub(r'`([^`]+)`',r'<code>\1</code>',x)
        x=re.sub(r'\[([^\]]+)\]\(([^)]+)\)',r'<a href="\2">\1</a>',x)
        return x
    parts=[]
    for chunk in md.strip().split('\n\n'):
        x=chunk.strip()
        if x.startswith('# '):parts.append('<h1>'+inline(x[2:])+'</h1>')
        elif x.startswith('## '):parts.append('<h2>'+inline(x[3:])+'</h2>')
        elif x.startswith('!['):
            alt,name=re.match(r'!\[([^\]]+)\]\(([^)]+)\)',x).groups()
            enc=base64.b64encode((P/name).read_bytes()).decode()
            parts.append(f'<img alt="{escape(alt)}" src="data:image/png;base64,{enc}">')
        elif x.startswith('|'):
            b=['<div class="scroll"><table>']
            for i,l in enumerate(x.splitlines()):
                if i==1:continue
                t='th' if i==0 else 'td'
                b.append('<tr>'+''.join(f'<{t}>{inline(v.strip())}</{t}>' for v in l.strip('|').split('|'))+'</tr>')
            parts.append(''.join(b)+'</table></div>')
        elif x.startswith('* '):parts.append('<ul>'+''.join('<li>'+inline(item[2:])+'</li>' for item in x.splitlines())+'</ul>')
        else:parts.append('<p>'+inline(x)+'</p>')
    return ''.join(parts)
if __name__=='__main__':
    content=render(make())
    html="""<!DOCTYPE html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Выбор потенциала для циркониевых расплавов</title>
<style>
body{margin:0;background:#f3f6f6;color:#172e40;font:17px/1.56 'Segoe UI',Arial,sans-serif}
main{max-width:1020px;margin:auto;padding:4% 6%;background:white;border-top:6px solid #106a60}
header{font-size:13px;letter-spacing:1.7px;color:#106a60;font-weight:600;text-transform:uppercase}
h1,h2{line-height:1.2;letter-spacing:-.02em}h1{font-size:clamp(28px,4vw,42px);max-width:850px;margin:.5em 0}
h2{font-size:1.45em;border-top:1px solid #cddfdf;padding-top:1em;margin-top:1.6em}p,li{max-width:90ch}li{margin:.6em 0}
a{color:#06655e;text-underline-offset:3px}strong{color:#12394a}h1+p{color:#113c39;padding:1em 1.3em;background:#eaf6f2;border-left:4px solid #106a60}
img{display:block;width:100%;margin:18px 0;height:auto}.scroll{overflow-x:auto}table{font-size:15px;border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
td,th{padding:10px 12px;text-align:right;border-bottom:1px solid #dae3e6}th{color:#f4f8fa;background:#173849;font-weight:600}td:first-child,th:first-child{text-align:left}
tr:nth-child(2n){background:#f3f7f8}tr:hover td{background:#e3f2ee}
@media print{body{background:white;font-size:11pt}main{padding:0}h1,h2{break-after:avoid}table,img,tr{break-inside:avoid}table{font-size:9pt}}
</style><main><header>Молекулярная динамика &nbsp; / &nbsp; Выбор модели &nbsp; / &nbsp; 25.12.2026</header>"""+content+'</main></html>'
    (P/'model_selection.html').write_text(html,encoding='utf-8')
