"""Offline reader for the main CSV results. No service, network or external libraries needed by the reader."""
import json,os
from pathlib import Path
import pandas as pd
os.chdir(Path(__file__).resolve().parent)
tabs=[]
def add(text,f,cols,note):
 df=pd.read_csv(f+'.csv')
 if 'idx' in df:df['idx']=df['idx'].astype('Int64')
 if cols:df=df[cols.split()]
 tabs.append(dict(text=text,note=note,cols=list(df),rows=json.loads(df.to_json(orient='values',double_precision=6,force_ascii=False))))
add('Реестр статей','input/articles','id system stage authors title journal doi pages filename','D24 обозначает статью Deffrennes. Номер в остальных строках соответствует перечню CALPHAD_articles. Полный реестр со ссылками и SHA-256 находится в input/articles.csv.')
add('Бинарные расплавы','results/D1_binary','idx system form temp T_file H M G RK C MD reference_class old_ref','H — опорная энтальпия. M — Миедема из главы, G — GRACE, RK — LightGBM/RK, C — исходная оценка CALPHAD, MD — Миедема по Deffrennes. Температуры в главе и имени файла показаны отдельно.')
add('Тройные расплавы','results/D2_ternary','idx system form temp T_file H M G RK C C2star C3 d3 article C3_sign','C — пилотная экстраполяция. C2star и C3 — без тройного члена и с ним. Для Cu–Ni–Zr дан печатный знак и отдельно C3_sign. Для Ag–Cu–Ga показана комбинация двух публикаций.')
add('Проверка Cu–Ni–Zr','results/W2000_link138','idx form review run step T H_chapter H Cu_mid Ni_mid Zr_mid dx_mid_max Cu_end Ni_end Zr_end','Строки 564–701. mid — полусумма составов, end — состав после добавки. dx_mid_max — наибольшая разность атомных долей относительно главы. Фильтры по тексту binary, sign, charge_run5 выделяют проблемные случаи.')
add('Al–Cu–Zr, 1485 К','results/W1998_full','table series step element amount_mmol use Al Cu Zr H C2 C2star C3 RK dx','Таблицы 3 и 5 статьи № 01. В основную серию входят строки use = да. Здесь взяты восстановленные составы.')
add('Deffrennes, 52 системы','results/D2_paper52','system a b c H C2_paper RK e_C2_paper e_RK exp dig doi','a, b, c — ат.% в порядке записи элементов. C2_paper — готовый столбец из mmc3. e — расчёт минус опора.')
add('Сводка','results/comparison','group method n systems mae mae_equal bias rmse','Основные группы — bin157, bin118, tern427, tern266, FM16. В FM16 символ G обозначает GRACE главы, GRACE — модель бенчмарка. В колонке mae_equal вес систем одинаков.')
add('Статус выводов','results/D4_claims','','Условия, при которых выводы можно включить в главу.')
template="""<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Глава 1 · Сопоставление</title>
<style>body{font:16px/1.45 system-ui,sans-serif;color:#152e3b;background:#f5f8f8;margin:2.5vw}header{font-size:14px;font-weight:600;color:#136d65}h1{font-size:26px;margin:6px 0 18px}select,input{font:inherit;padding:8px;border:1px solid #94adb4;border-radius:4px;max-width:100%;margin:0 10px 6px 0}section{max-height:64vh;overflow:auto;border:1px solid #becfd4}table{border-spacing:0;background:white;width:100%;font-size:14px;font-variant-numeric:tabular-nums}th,td{padding:8px 12px;text-align:left;max-width:34em;border-bottom:1px solid #dce4e5;vertical-align:top}th{position:sticky;top:0;background:#174a5c;color:white;white-space:nowrap;cursor:pointer}tr:nth-child(even){background:#f0f6f7}tr:hover{background:#fff1d5}td:nth-child(1){font-weight:bold;white-space:nowrap}p{max-width:1060px}small{color:#305660}#ct{white-space:nowrap}td.text{min-width:15em}td.num{text-align:right}</style>
<header>А. В. МАЙОРОВА · ГЛАВА 1 · 30.12.2026</header><h1>Энтальпии смешения расплавов</h1>
<select id="sel" aria-label="Таблица"></select><input id="query" placeholder="Система, номер или слово" type="search" aria-label="Поиск"><span id="ct"></span><p id="help"></p>
<section id="panel"><table><thead id="heads"></thead><tbody id="rows"></tbody></table></section>
<p><small>Нажмите на заголовок для сортировки. Энергии в кДж/моль атомов, температуры в К, составы в долях, кроме таблицы 52 систем. Прочерк означает отсутствие значения. Для расчётов используйте CSV с исходной точностью.</small></p>
<script>const tabs=DATA;const $=n=>document.getElementById(n);let order=-1,asc=1;
function cell(el,s,tag='td'){let c=document.createElement(tag);c.textContent=s;el.appendChild(c);return c}
function draw(){const t=tabs[+$('sel').value];$('help').textContent=t.note;const q=$('query').value.toLowerCase().trim().replace(/[–—]/g,'-');let a=t.rows.filter(r=>r.join(' ').toLowerCase().replace(/[–—]/g,'-').includes(q));if(order>=0)a.sort((x,y)=>x[order]==null?1:y[order]==null?-1:asc*(x[order]<y[order]?-1:x[order]>y[order]?1:0));$('ct').textContent=a.length+' из '+t.rows.length;$('heads').replaceChildren();let h=document.createElement('tr');$('heads').appendChild(h);t.cols.forEach((n,i)=>{let el=cell(h,n+(i===order?(asc===1?' ↑':' ↓'):''),'th');el.onclick=()=>{asc=order===i?-asc:1;order=i;draw()}});$('rows').replaceChildren();for(let r of a){let tr=document.createElement('tr');$('rows').appendChild(tr);for(let v of r){let e=cell(tr,v==null?'—':typeof v==='boolean'?(v?'да':'нет'):typeof v==='number'?v.toLocaleString('ru-RU',{maximumFractionDigits:5,useGrouping:false}):v);if(typeof v==='number')e.className='num';else if(v&&String(v).length>32)e.className='text'}}$('panel').scrollTop=0}
tabs.forEach((t,i)=>$('sel').add(new Option(t.text,i)));$('sel').onchange=()=>{order=-1;$('query').value='';draw()};$('query').oninput=draw;draw()</script></html>"""
Path('index.html').write_text(template.replace('DATA',json.dumps(tabs,ensure_ascii=False).replace('<','\\u003c')),encoding='utf8')
