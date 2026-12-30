// Run with the bundled Node from GFA_Benchmark. No fitting or changes to CSV inputs.
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {Workbook, SpreadsheetFile, FileBlob} from '@oai/artifact-tool';
const dir=path.resolve(process.argv[2]), dest=path.join(dir,'GFA_LIT03_results.xlsx');
const proof=path.basename(dir).startsWith('lit01_check_')?path.join(dir,'previews'):path.resolve('literature_models/third/proof/physics/previews');
await fs.mkdir(proof,{recursive:true});
async function read(base,sep=','){
  const text=(await fs.readFile(path.join(dir,base+(sep===','?'.csv':'.tsv')),'utf8')).replace(/^\uFEFF/,'');
  let row=[],header,cell='',quoted=false,rows=[];
  for(let i=0;i<=text.length;i++){
    const c=text[i]??'\n';
    if(c==='"'){
      if(quoted&&text[i+1]==='"'){cell+='"';i++}else quoted=!quoted;
    }else if(!quoted&&(c===sep||c==='\n')){
      row.push(cell);cell='';
      if(c==='\n'){
        if(row.length>1||row[0]){
          if(!header)header=row;
          else{assert.equal(row.length,header.length,base);rows.push(Object.fromEntries(header.map((h,j)=>[h,row[j]])))}
        }
        row=[];
      }
    }else if(c!=='\r')cell+=c;
  }
  assert(!quoted);return rows;
}
const wb=Workbook.create({defaultFont:'Helvetica Neue'});
const num=x=>x===''||x==null||!Number.isFinite(+x)?null:+x;
const txt=x=>x||null;
const pct='0.00%', mm='0.000', whole='#,##0', prob='0.0000';
const priority='H negP PHS PHS_Gallego PHSS_Gallego PHS_Gallego_gate PHS_Bhatt_gate PHS_Bhatt_Gallego Z22_CNN Z22_all Z22_clip M11_NN M11_XGB RF CTRL_CNN100 CTRL_S4_RF Random'.split(' ');
const diagnostic=k=>k.startsWith('M11_archive');
const selected=k=>!!k&&!diagnostic(k);
const control=k=>['CTRL_CNN100','CTRL_S4_RF'].includes(k);
const role=k=>control(k)?'Свой контроль':k==='Z22_all'?'Без порога':/^(PHS_|PHSS_|Z22_|M11_)/.test(k)?'Сверка статей':'Ориентир';
const rank=id=>priority.indexOf(id)<0?100:priority.indexOf(id);
const sort=(a,b)=>rank(a.model_id)-rank(b.model_id)||a.model_id.localeCompare(b.model_id);
const strict=row=>row.variant==='strict'&&selected(row.model_id);
const summary=await read('summary'), main=summary.filter(strict).sort((a,b)=>b.full.localeCompare(a.full)||sort(a,b));
const systems=(await read('by_system')).filter(strict).sort(sort);
const diagnosticsRows=summary.filter(r=>diagnostic(r.model_id)&&r.variant==='diagnostic').sort(sort);
const labels=(await read('labels')).sort((a,b)=>a.system.localeCompare(b.system)||a.series_id.localeCompare(b.series_id)||b.low-a.low);
const allRecords=await read('predictions');
const predictions=allRecords.filter(strict);
const snapshot=predictions[0].snapshot;
const tabs=['Сводка','Системы','Прогнозы','Блокировка','Совпадения','Таблица 2 M11','Формулы','Диагностика','Диагностика по ID','Отбор','Локализация','Воронка','Сравнения','Панели','Измерения','Реестр','Загрузки'];
const sheets=Object.fromEntries(tabs.map(n=>[n,wb.worksheets.add(n)]));
function col(j){
  let n=j+2,name='';
  while(n){n--;name=String.fromCharCode(65+n%26)+name;n=Math.floor(n/26)}
  return name;
}
const sizes={};
function page(name,title,note,schema,rows,wrap=false){
  const s=sheets[name],n=rows.length,w=schema.length;
  const block=(r,c,h,k)=>s.getRangeByIndexes(r-1,c,h,k);
  sizes[name]=[n,w];s.showGridLines=false;
  s.getRange('A1').format.columnWidthPx=22;
  const font={name:'Helvetica Neue',size:10,color:'#223B46'};
  const top=block(2,1,1,w);
  top.format.borders={bottom:{style:'thin',color:'#75A6A4'}};
  top.format.rowHeight=25;
  s.getRange('B2').values=[[title]];
  s.getRange('B2').format.font={...font,bold:true,size:14,color:'#124F55'};
  s.getRange('B3').values=[[name]];
  s.getRange('B3').format.font={...font,bold:true,color:'#2C716E'};
  s.getRange('B5').values=[[note]];
  s.getRange('B5').format.font={...font,color:'#485E69'};
  s.getRange('B5').format.rowHeight=21;
  s.getRange('A6').values=[['x']];s.getRange('A6').format.font={...font,color:'#B0C3C6'};
  const heads=block(6,1,1,w);
  heads.values=[schema.map(z=>z[1])];
  if(n){
    const values=block(7,1,n,w);
    values.values=rows.map(r=>schema.map(([key,,width,fmt])=>fmt?num(r[key]):txt(r[key])));
    const t=s.tables.add('B6:'+col(w-1)+(n+6),true,'Records'+tabs.indexOf(name)+'Data');
    t.style='TableStyleLight1';t.showFilterButton=true;
    values.format.font=font;values.format.verticalAlignment='center';
    values.format.rowHeight=wrap?94:17;
    if(wrap)values.format.wrapText=true;
    if(name==='Формулы'){
      block(7,6,n,1).format.fill='#EEF7F5';
      block(7,9,n,1).format.fill='#EEF7F5';
    }
    if(name==='Отбор'){
      block(7,13,n,1).format.wrapText=true;
      rows.forEach((row,i)=>{
        if((row.boundary||'').length>68)block(7+i,13,1,1).format.rowHeight=Math.min(400,17*Math.ceil(row.boundary.length/65));
      });
    }
    block(7,1,n,1).format.font={...font,bold:true,color:'#164E52'};
  }
  heads.format.fill='#D4EBE7';heads.format.font={...font,bold:true,color:'#124F55'};
  heads.format.wrapText=true;heads.format.horizontalAlignment='center';heads.format.verticalAlignment='center';heads.format.rowHeight=33;
  schema.forEach(([k,h,width,f],j)=>{
    block(6,j+1,1,1).format.columnWidthPx=width||112;
    if(n&&f)block(7,j+1,n,1).setNumberFormat(f);
  });
  s.freezePanes.freezeRows(6);s.freezePanes.freezeColumns(2);
  return s;
}
const id=['model_id','Метод',205], sys=['system','Система',125], series=['series','Серия и источник',545];
const count=(key,h,w=95)=>[key,h,w,whole], share=(key,h,w=103)=>[key,h,w,pct], val=(key,h,w=111)=>[key,h,w,mm];
const metrics=[share('C','C'),share('hit2','Hit@2'),val('mae','MAE, мм'),val('best2','Лучший из двух, мм'),val('regret2','Потеря, мм'),val('rmse','RMSE, мм'),val('medae','MedAE, мм'),val('bias','Смещение, мм'),val('mae5','MAE при D ≥ 5, мм',123)];
const coverage=[count('systems','Систем'),count('series','Серий'),count('sources','Источников',120),count('pairs','Пар')];
const sensitivity=[share('C_exact','C без допуска',117),share('C_tol','C с допуском',117),share('hit2_exact','Hit@2 без допуска',120),share('hit2_tol','Hit@2 с допуском',120)];
page('Системы','Ранжирование и прогноз диаметра по системам','by_system.csv   /   strict. Включены полные серии. Внутри системы их показатели имеют одинаковый вес.',
  [id,sys,...metrics,count('n','Составов'),count('series','Серий'),count('pairs','Пар'),count('right','Верных'),count('wrong','Ошибок'),count('tied','Ничьих'),...sensitivity,['source_group','Источник',375]],systems);
const coverageFlag=['coverage','Охват',117];
const annotate=r=>({...r,role:role(r.model_id),coverage:String(r.full).toLowerCase()==='true'?'Полный':'Частичный'});
const overview=page('Сводка',snapshot+'    /    Сверка пяти статей на выборке из '+labels.length+' составов',
  'C и Hit@2 оценивают ранжирование. Для H₁ сравнивают MAE. '+(snapshot==='R9'?'В strict строка Z22_all дублирует Z22_CNN. ':'')+'Пустые ячейки означают отсутствие оценки.',
  [id,['role','Роль',155],...metrics,coverageFlag,...coverage,count('points','Прогнозов',112),count('complete_points','Составов в расчёте',110),share('micro_C','C по парам')],main.map(annotate));
const keys="'Системы'!$B$7:$B$"+(systems.length+6);
const formulas=main.map((r,i)=>metrics.map(([key],j)=>{
  const letter=col(2+j),data="'Системы'!$"+letter+"$7:$"+letter+"$"+(systems.length+6);
  return num(r[key])==null?'':'=AVERAGEIF('+keys+',$B'+(i+7)+','+data+')';
}));
overview.getRange('D7:L'+(6+main.length)).formulas=formulas;
overview.getRange('D7:F'+(6+main.length)).format.fill='#EFF8F6';
for(let i=0;i<main.length;i++){
  if(annotate(main[i]).coverage==='Частичный')overview.getRange('M'+(i+7)).format.fill='#FEF2CF';
  if(control(main[i].model_id)||main[i].model_id==='Z22_all')overview.getRange('B'+(i+7)+':C'+(i+7)).format.fill='#FCEAC8';
}
const obs=['obs_id','ID наблюдения',184],formula=['formula','Состав',212],actual=val('low','Dmax, мм');
const subset=main.filter(r=>num(r.mae)!==null).map(r=>r.model_id);
const ranks=['H','negP','PHS',...main.map(r=>r.model_id).filter(k=>/^PHSS?_/.test(k)),'X21_C','X21_R'].filter(k=>main.some(r=>r.model_id===k));
const index=new Map(predictions.map(p=>[p.obs_id+'|'+p.model_id,p]));
assert.equal(index.size,predictions.length);
page('Прогнозы','H₁    /    Индивидуальные прогнозы и исходные баллы','labels.csv и predictions.csv   /   strict. Прогноз в мм берётся из pred_mm. Баллы применяются только для ранжирования.',
  [sys,formula,actual,obs,...subset.map(k=>val(k,k+', мм',Math.max(119,k.length*9+50))),...ranks.map(k=>[k+'_score',k==='X21_C'?'X21_C, P(D ≥ 5 | D ≥ 1)':k+', балл',Math.max(159,k.length*9+65),k==='X21_C'?pct:'0.000000'])],
  labels.map(r=>({...r,...Object.fromEntries([...subset.map(k=>[k,index.get(r.obs_id+'|'+k)?.pred_mm]),...ranks.map(k=>[k+'_score',index.get(r.obs_id+'|'+k)?.score])])})));
const groups=(await read('by_series')).filter(strict).sort(sort);
page('Блокировка','Обучение вне всей внешней панели','summary.csv   /   blocked. Вся панель и её источники исключены до обучения. Сравнивать следует модели с одинаковым охватом.',
  [id,['role','Роль',150],coverageFlag,...metrics,...coverage],summary.filter(r=>r.variant==='blocked'&&selected(r.model_id)).sort(sort).map(annotate));
const yes=v=>String(v).toLowerCase()==='true'||String(v)==='1'?'Да':String(v).toLowerCase()==='false'||String(v)==='0'?'Нет':null;
const history=await read('methods/history/matches');
page('Совпадения','История исходных составов и надсистем','methods/history/matches.csv   /   exact означает совпадение состава. superset указывает на надсистему. Пустой ID соответствует отсутствию прямого сопоставления.',
  [['dataset','Массив данных',163],sys,count('row','Строка'),['kind','Совпадение',128],['synthetic_ru','Синтетика',116],['source_formula','Исходный состав',242],val('source_mm','Исходный D, мм',120),obs,formula,val('measured','D панели, мм',124),['agrees_ru','Диаметры равны',139],['source_key','Нормированный состав',460]],
  history.map(r=>({...r,synthetic_ru:yes(r.synthetic),agrees_ru:yes(r.agrees)})));
page('Таблица 2 M11','Проверка опубликованных метрик M11','methods/history/m11_table2.csv   /   Сопоставление архива и статьи при точности публикации. Значения относятся к исходной проверке авторов.',
  [['model','Вариант модели',320],['metric','Показатель',130],['statistic','Статистика',152],['archive','Архив',152,'0.000000'],val('article','Статья',149),['delta','Разность',148,'0.000000'],['matches','Совпадение при округлении до 3 знаков',204]],
  (await read('methods/history/m11_table2')).map(r=>({...r,matches:yes(r.same_3digits)})));
const physicalPath=await fs.stat(path.join(dir,'methods/physics/examples.csv')).then(()=> 'methods/physics/examples').catch(()=>path.relative(dir,path.resolve('literature_models/third/proof/physics/examples')));
const sources={B:'Bhatt 2007',R:'Rao 2012',V:'Vincent 2012'};
const controls=await read(physicalPath);
page('Формулы','Проверка исходных примеров PHS и PHSS','examples.csv   /   Знаки как в статьях. H, PHS и PHSS в кДж/моль. Разность равна расчёту минус публикация. S и M обозначают две нормированные энтропии.',
  [['paper','Статья',139],['table','Таблица',100],['formula','Состав',220],val('PHS','PHS статьи',123),val('PHS_calc','PHS расчёт',123),val('delta_PHS','Разность PHS',116),val('PHSS','PHSS статьи',123),val('PHSS_calc','PHSS расчёт',123),val('delta_PHSS','Разность PHSS',126),val('H','H статьи'),val('H_calc','H расчёт'),val('M','M статьи'),val('M_calc','M расчёт'),val('S','S статьи'),val('S_calc','S расчёт'),val('sum_printed','Сумма, ат.%',120),['id','Блок в источнике',210]],
  controls.map(r=>({...r,paper:sources[r.table[0]]})));
page('Диагностика','Прямой проход с архивными весами M11','summary.csv   /   Архивные прогнозы показаны отдельно от независимого переобучения. Пересечения с исходными данными приведены на листе «Совпадения».',
  [id,['variant','Режим',196],coverageFlag,...metrics,...coverage],diagnosticsRows.map(annotate));
const diagIndex=new Map(allRecords.filter(r=>diagnostic(r.model_id)&&r.variant==='diagnostic').map(r=>[[r.variant,r.model_id,r.obs_id].join('|'),r.pred_mm]));
const diagCols=diagnosticsRows.map(r=>[r.variant,r.model_id].join('|'));
page('Диагностика по ID','Прогнозы в диагностических режимах','predictions.csv   /   Архивные веса M11. '+(snapshot==='R9'?'Прогнозы есть для 56 из 120 составов. Пропуски связаны с отсутствием Yb в словаре.':'Пустые ячейки означают отсутствие оценки.'),
  [sys,formula,actual,obs,...diagCols.map((k,i)=>val(k,diagnosticsRows[i].model_id+', мм',202))],
  labels.map(r=>({...r,...Object.fromEntries(diagCols.map(k=>[k,diagIndex.get(k+'|'+r.obs_id)]))})));
page('Отбор','Две плавки и наблюдаемые лидеры','by_series.csv   /   strict. Отфильтруйте серии с одним лидером. Среди равных баллов оставшиеся места распределяются равновероятно.',
  [id,sys,count('leaders','Лидеров'),count('observed','Опытов'),count('covered','Прогнозов',116),...metrics.slice(0,2),...metrics.slice(3,5),['measured','Лидеры по Dmax',405],['fixed','Выбраны обязательно',227],count('slots','Осталось мест'),['boundary','Равные баллы на границе',600],series],groups);
const primary=r=>+r.cells===40000&&+r.threshold===5&&+r.q===.2&&r.mode==='area';
const measures=[share('R','R, хорошие'),share('U','U, все'),share('F','F, прочие'),share('R_minus_U','R − U'),share('R_minus_F','R − F')];
page('Локализация','H₂    /    Сохранение опытов с Dmax ≥ 5 мм','area.csv   /   20% площади, 40 000 ячеек. Для серий без хороших опытов R не определена. Разности приведены для смешанных серий.',
  [id,sys,count('n','Опытов'),count('good','D ≥ 5 мм'),...measures,share('area1','Центр 1'),share('area2','Центр 2'),share('intersection','Пересечение',125),share('union','Объединение',131),series],
  (await read('area')).filter(r=>primary(r)&&selected(r.model_id)&&(!r.variant||r.variant==='strict')).sort((a,b)=>sort(a,b)||b.good-a.good));
const funnel=(await read('funnel')).filter(r=>selected(r.filter)&&(+r.q===.2||(+r.q===1&&r.filter==='H')));
page('Воронка','Двухэтапный отбор из списка кандидатов','funnel.csv   /   Бюджет 20% списка, минимум два состава. Для H также показан контроль при 100%. Потери второго этапа дополнительные.',
  [['filter','Фильтр',198],sys,['second','Второй этап',198],['selected_model','Метод отбора',198],share('q','Бюджет'),count('n','На входе'),count('kept','Осталось'),share('fraction','Доля'),share('hit2','Hit@2'),val('best2_mm','Лучший D, мм'),val('regret2_mm','Потеря, мм'),share('loss_good1','Потеря хороших 1',125),share('loss_good2_extra','Потеря хороших 2',125),share('loss_leader1','Потеря лидеров 1',125),share('loss_leader2_extra','Потеря лидеров 2',125),['mc_se','Ошибка МК',123,prob],['status','Статус',190],series],funnel.sort((a,b)=>rank(a.filter)-rank(b.filter)));
page('Сравнения','Парные эффекты на общих сериях','paired.csv   /   strict. Положительный эффект в пользу базового метода. Для MAE и потери единица измерения — мм, для C и Hit@2 — доля.',
  [['reference','Базовый метод',129],['other','Соперник',200],['metric','Метрика',115],['unit','Блок',143],count('n','Блоков'),val('effect','Эффект'),val('lo','Нижняя 95%'),val('hi','Верхняя 95%'),count('wins','Побед'),count('losses','Поражений',116),count('ties','Ничьих'),['p_sign','p знаков',108,prob],['p_holm','p Холма',108,prob]],(await read('paired')).filter(r=>r.variant==='strict'&&selected(r.other)&&selected(r.reference)));

page('Панели','Сравнения на подмножествах','panels.csv   /   common обозначает общее пересечение. Строки с различным охватом требуют парного сравнения на общих сериях.',
  [['panel','Подмножество',195],id,coverageFlag,...coverage,count('complete_points','Составов'),...metrics],(await read('panels')).filter(strict).map(annotate));

page('Измерения','Экспериментальные данные и источники','labels.csv   /   Исходные доли x₁, x₂ и x₃ соответствуют порядку элементов в названии системы. Идентификатор связывает запись с листом «Прогнозы».',
  [sys,formula,actual,obs,...['x1','x2','x3'].map(k=>share(k,k)),['method','Метод получения',230],['source_group','Группа источников',378],['doi','DOI',350],['page','Страница',100],['location','Позиция',222],['series_id','Серия',575]],labels);
page('Реестр','Литературные методы и границы воспроизведения','model_registry.tsv   /   Статусы относятся к конкретной реализации. Полная запись источника и условия проверки приведены в карточке метода.',
  [id,['label','Метод из публикации',260],['implementation','Реализация',185],['confirmation','Контроль',178],['independence','Независимость',172],count('points','Составов'),['result','Что удалось проверить',430],['missing','Какие данные требуются',412],['doi','DOI',258],['url','Первоисточник',377],['evidence','Материалы проверки',195]],await read('model_registry','\t'),true);
const downloads=await read('downloads');
page('Загрузки','Материалы для дальнейшей проверки','downloads.csv   /   Запросы, ограничения доступа и ссылки на источники. Приоритет сохранён из реестра расчёта.',
  [['priority','Приоритет',119],id,['item','Материал',272],['need','Что требуется проверить',450],['access','Состояние доступа',247],['url','Адрес источника',426]],downloads,true);
function verify(book){
  const s=book.worksheets.getItem('Сводка'), values=s.getRange('D7:L'+(main.length+6)).values;
  main.forEach((r,i)=>metrics.forEach(([k],j)=>{
    const x=num(r[k]), y=values[i][j];
    assert(x==null?(y==null||y===''):(typeof y==='number'&&Math.abs(x-y)<1e-10),r.model_id+' '+k+' expected '+x+' got '+y);
  }));
}
wb.recalculate();
verify(wb);
const file=await SpreadsheetFile.exportXlsx(wb);
await file.save(dest);
console.log('Saved',dest,sizes);
const test=await SpreadsheetFile.importXlsx(await FileBlob.load(dest));
verify(test);
assert(main.length>0&&systems.length>0);
const first=test.worksheets.getItem('Системы').getRange('D'+(7+systems.findIndex(r=>r.model_id===main[0].model_id)));
const initial=first.values[0][0];
first.values=[[initial+.01]];
test.recalculate();
assert(Math.abs(test.worksheets.getItem('Сводка').getRange('D7').values[0][0]-Number(main[0].C))>1e-8);
first.values=[[initial]];test.recalculate();verify(test);
console.log('Reopened, recalculated and verified against summary.csv');
console.log((await wb.inspect({kind:'table',range:'Сводка!B6:F9',include:'values,formulas',tableMaxRows:4,tableMaxCols:5,maxChars:650})).ndjson);
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:5},maxChars:450})).ndjson);
for(const [i,name] of tabs.entries()){
  const preview=await wb.render({sheetName:name,range:'A1:'+col(Math.min(sizes[name][1]-1,10))+(['Реестр','Загрузки'].includes(name)?9:13),scale:.85,format:'png'});
  await fs.writeFile(path.join(proof,i+'.png'),new Uint8Array(await preview.arrayBuffer()));
}
const diagnostics=dest+'.inspect.ndjson';
if(await fs.stat(diagnostics).catch(()=>null))await fs.rename(diagnostics,path.join(proof,path.basename(diagnostics)));
