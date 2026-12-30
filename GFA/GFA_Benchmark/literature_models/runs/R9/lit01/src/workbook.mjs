// Run with the bundled Node from GFA_Benchmark. No fitting or changes to CSV inputs.
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {Workbook, SpreadsheetFile, FileBlob} from '@oai/artifact-tool';
const dir=path.resolve(process.argv[2]), dest=path.join(dir,'GFA_LIT01_results.xlsx');
const proof=path.resolve('literature_models/control/book');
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
const priority='H negP W B_delta_Hmix RF Random X20_RF DU22_Magpie M05_RQGPR M09_RF16 M13_CBNN Z23_stack gamma1 gamma2 gamma3 APE_mean APE_cluster PHS X21_C X21_R Median HE'.split(' ');
const rank=id=>priority.indexOf(id)<0?100:priority.indexOf(id);
const sort=(a,b)=>rank(a.model_id)-rank(b.model_id)||a.model_id.localeCompare(b.model_id);
const strict=row=>row.variant==='strict';
const summary=await read('summary'), main=summary.filter(strict).sort((a,b)=>b.full.localeCompare(a.full)||sort(a,b));
const systems=(await read('by_system')).filter(strict).sort(sort);
const labels=(await read('labels')).sort((a,b)=>a.system.localeCompare(b.system)||a.series_id.localeCompare(b.series_id)||b.low-a.low);
const predictions=(await read('predictions')).filter(strict);
const snapshot=predictions[0].snapshot;
const tabs=['Сводка','Системы','Прогнозы','Отбор','Локализация','Площадь','Воронка','Сравнения','Устойчивость','Панели','Режимы','Время','Измерения','Реестр'];
const sheets=Object.fromEntries(tabs.map(n=>[n,wb.worksheets.add(n)]));
const col=j=>j<25?String.fromCharCode(66+j):'A'+String.fromCharCode(40+j);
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
const id=['model_id','Метод',167], sys=['system','Система',125], series=['series','Серия и источник',545];
const count=(key,h,w=95)=>[key,h,w,whole], share=(key,h,w=103)=>[key,h,w,pct], val=(key,h,w=111)=>[key,h,w,mm];
const metrics=[share('C','C'),share('hit2','Hit@2'),val('mae','MAE, мм'),val('best2','Лучший из двух, мм'),val('regret2','Потеря, мм'),val('rmse','RMSE, мм'),val('medae','MedAE, мм'),val('bias','Смещение, мм'),val('mae5','MAE при D ≥ 5, мм',123)];
const coverage=[count('systems','Систем'),count('series','Серий'),count('sources','Источников',120),count('pairs','Пар')];
const sensitivity=[share('C_exact','C без допуска',117),share('C_tol','C с допуском',117),share('hit2_exact','Hit@2 без допуска',120),share('hit2_tol','Hit@2 с допуском',120)];
page('Системы','Ранжирование и прогноз диаметра по системам','by_system.csv   /   strict. Включены полные серии. Внутри системы их показатели имеют одинаковый вес.',
  [id,sys,...metrics,count('n','Составов'),count('series','Серий'),count('pairs','Пар'),count('right','Верных'),count('wrong','Ошибок'),count('tied','Ничьих'),...sensitivity,['source_group','Источник',375]],systems);
const coverageFlag=['coverage','Охват',117];
const annotate=r=>({...r,coverage:r.full==='True'?'Полный':'Частичный'});
const overview=page('Сводка',snapshot+'    /    Ранжирование и прогноз Dmax для '+labels.length+' составов',
  'H₁ оцениваем по MAE. C и Hit@2 показывают качество ранжирования. Средние по системам рассчитаны для полных серий. Пустая ячейка означает отсутствие оценки.',
  [id,coverageFlag,...metrics,...coverage,count('points','Прогнозов',112),count('complete_points','Составов в расчёте',110),share('micro_C','C по парам')],main.map(annotate));
const keys="'Системы'!$B$7:$B$"+(systems.length+6);
const formulas=main.map((r,i)=>metrics.map(([key],j)=>{
  const letter=col(2+j),data="'Системы'!$"+letter+"$7:$"+letter+"$"+(systems.length+6);
  return num(r[key])==null?'':'=AVERAGEIF('+keys+',$B'+(i+7)+','+data+')';
}));
overview.getRange('D7:L'+(6+main.length)).formulas=formulas;
overview.getRange('D7:F'+(6+main.length)).format.fill='#EFF8F6';
for(let i=0;i<main.length;i++)if(main[i].full!=='True')overview.getRange('C'+(i+7)).format.fill='#FEF2CF';
const obs=['obs_id','ID наблюдения',184],formula=['formula','Состав',212],actual=val('low','Dmax, мм');
const subset=['H','RF','X20_RF','DU22_Magpie','M05_RQGPR','M09_RF16','M13_CBNN','Z23_stack','gamma1','gamma2','gamma3','W','negP','PHS','APE_mean'];
const ranks=['H','H15','negP','W','gamma1','X21_C','X21_R'];
const index=new Map(predictions.map(p=>[p.obs_id+'|'+p.model_id,p]));
assert.equal(index.size,predictions.length);
page('Прогнозы','H₁    /    Индивидуальные прогнозы и исходные баллы','labels.csv и predictions.csv   /   strict. Прогноз в мм берётся из pred_mm. Баллы применяются только для ранжирования.',
  [sys,formula,actual,...subset.map(k=>val(k,k+', мм',Math.max(119,k.length*9+50))),...ranks.map(k=>[k+'_score',k==='X21_C'?'X21_C, P(D ≥ 5 | D ≥ 1)':k+', балл',159,k==='X21_C'?pct:'0.000000']),obs],
  labels.map(r=>({...r,...Object.fromEntries([...subset.map(k=>[k,index.get(r.obs_id+'|'+k)?.pred_mm]),...ranks.map(k=>[k+'_score',index.get(r.obs_id+'|'+k)?.score])])})));
const groups=(await read('by_series')).filter(strict).sort(sort);
page('Отбор','Две плавки и наблюдаемые лидеры','by_series.csv   /   strict. Отфильтруйте серии с одним лидером. Среди равных баллов оставшиеся места распределяются равновероятно.',
  [id,sys,count('leaders','Лидеров'),count('observed','Опытов'),count('covered','Прогнозов',116),...metrics.slice(0,2),...metrics.slice(3,5),['measured','Лидеры по Dmax',405],['fixed','Выбраны обязательно',227],count('slots','Осталось мест'),['boundary','Равные баллы на границе',600],series],groups);
const primary=r=>+r.cells===40000&&+r.threshold===5&&+r.q===.2&&r.mode==='area';
const measures=[share('R','R, хорошие'),share('U','U, все'),share('F','F, прочие'),share('R_minus_U','R − U'),share('R_minus_F','R − F')];
page('Локализация','H₂    /    Сохранение опытов с Dmax ≥ 5 мм','area.csv   /   20% площади, 40 000 ячеек. Для серий без хороших опытов R не определена. Разности приведены для смешанных серий.',
  [id,sys,count('n','Опытов'),count('good','D ≥ 5 мм'),...measures,share('area1','Центр 1'),share('area2','Центр 2'),share('intersection','Пересечение',125),share('union','Объединение',131),series],
  (await read('area')).filter(primary).sort((a,b)=>sort(a,b)||b.good-a.good));
page('Площадь','H₂    /    Чувствительность к бюджету и разрешению','area_summary.csv   /   area. Для R учитываются системы с хорошими опытами, для U — все доступные. Разности усреднены по смешанным сериям.',
  [id,count('cells','Ячеек'),share('q','Площадь'),val('threshold','Порог, мм'),count('systems','Систем'),count('positive','С хорошими',122),...measures],
  (await read('area_summary')).filter(r=>r.mode==='area'&&(+r.cells===40000||(+r.threshold===5&&+r.q===.2))).sort((a,b)=>Number(primary(b))-Number(primary(a))||sort(a,b)));
const funnel=(await read('funnel')).filter(r=>+r.q===.2||(+r.q===1&&['H','X21_C'].includes(r.filter)));
page('Воронка','Двухэтапный отбор из списка кандидатов','funnel.csv   /   Бюджет 20% списка, минимум два состава. Для H и X21_C показан также контроль при 100%. Потери второго этапа дополнительные.',
  [['filter','Фильтр',168],sys,['second','Второй этап',147],['selected_model','Метод отбора',165],share('q','Бюджет'),count('n','На входе'),count('kept','Осталось'),share('fraction','Доля'),share('hit2','Hit@2'),val('best2_mm','Лучший D, мм'),val('regret2_mm','Потеря, мм'),share('loss_good1','Потеря хороших 1',125),share('loss_good2_extra','Потеря хороших 2',125),share('loss_leader1','Потеря лидеров 1',125),share('loss_leader2_extra','Потеря лидеров 2',125),['mc_se','Ошибка МК',123,prob],['status','Статус',190],series],funnel.sort((a,b)=>rank(a.filter)-rank(b.filter)));
page('Сравнения','Парные эффекты на общих сериях','paired.csv   /   strict. Положительный эффект в пользу базового метода. Для MAE и потери единица измерения — мм, для C и Hit@2 — доля.',
  [['reference','Базовый метод',129],['other','Соперник',169],['metric','Метрика',115],['unit','Блок',143],count('n','Блоков'),val('effect','Эффект'),val('lo','Нижняя 95%'),val('hi','Верхняя 95%'),count('wins','Побед'),count('losses','Поражений',116),count('ties','Ничьих'),['p_sign','p знаков',108,prob],['p_holm','p Холма',108,prob]],(await read('paired')).filter(strict));
page('Устойчивость','Анализ чувствительности к составу выборки','sensitivity.csv   /   Для каждого сценария приведены число доступных систем и фактический размер выборки.',
  [['case','Сценарий',210],id,coverageFlag,count('systems','Систем'),count('sources','Источников',117),count('n','Составов'),count('pairs','Пар'),...metrics],(await read('sensitivity')).map(annotate));
page('Панели','Сравнения на подмножествах','panels.csv   /   common обозначает общее пересечение. Строки с различным охватом требуют парного сравнения на общих сериях.',
  [['panel','Подмножество',195],id,coverageFlag,...coverage,count('complete_points','Составов'),...metrics],(await read('panels')).filter(strict).map(annotate));
page('Режимы','Дополнительные режимы проверки','summary.csv и extended_summary.csv   /   Дополнительные эксперименты представлены отдельно от основной проверки strict.',
  [['variant','Режим',200],id,coverageFlag,...coverage,...metrics],[...summary.filter(r=>!strict(r)),...await read('extended_summary')].map(annotate));
page('Время','Вычислительные затраты','cost.csv   /   Время указано в секундах. Для сопоставления используйте один режим расчёта и одинаковые ресурсы.',
  [sys,['model','Метод',165],['mode','Режим',180],count('n','Объём'),count('repeats','Повторов',107),...['median_s','min_s','max_s','fit_all_s'].map((k,i)=>[k,['Медиана, с','Минимум, с','Максимум, с','Обучение, с'][i],126,'0.000000']),['device','Устройство',133],count('threads','Потоков')],await read('cost'));
page('Измерения','Экспериментальные данные и источники','labels.csv   /   Исходные доли x₁, x₂ и x₃ соответствуют порядку элементов в названии системы. Идентификатор связывает запись с листом «Прогнозы».',
  [sys,formula,actual,obs,...['x1','x2','x3'].map(k=>share(k,k)),['method','Метод получения',230],['source_group','Группа источников',378],['doi','DOI',350],['page','Страница',100],['location','Позиция',222],['series_id','Серия',575]],labels);
page('Реестр','Литературные методы и границы воспроизведения','model_registry.tsv   /   Статусы относятся к конкретной реализации. Полная запись источника и условия проверки приведены в карточке метода.',
  [id,['label','Метод из публикации',260],['implementation','Реализация',185],['confirmation','Контроль',178],['independence','Независимость',172],count('points','Составов'),['result','Что удалось проверить',430],['missing','Какие данные требуются',412],['doi','DOI',258],['url','Первоисточник',377],['evidence','Материалы проверки',195]],await read('model_registry','\t'),true);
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
  const preview=await wb.render({sheetName:name,range:'A1:'+col(Math.min(sizes[name][1]-1,10))+(name==='Реестр'?9:13),scale:.85,format:'png'});
  await fs.writeFile(path.join(proof,i+'.png'),new Uint8Array(await preview.arrayBuffer()));
}
const diagnostics=dest+'.inspect.ndjson';
if(await fs.stat(diagnostics).catch(()=>null))await fs.rename(diagnostics,path.join(proof,path.basename(diagnostics)));
