// Run with the bundled Node from GFA_Benchmark. No fitting or changes to CSV inputs.
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {Workbook, SpreadsheetFile, FileBlob} from '@oai/artifact-tool';
const dir=path.resolve(process.argv[2]), dest=path.join(dir,'GFA_LIT04_results.xlsx');
const proof=path.join(import.meta.dirname,'previews',path.basename(dir));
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
const priority='D05_Ward D05_plain D05_fixed D05_GFA H negP RF M05_RQGPR Random Median H15'.split(' ');
const selected=k=>!!k&&!k.startsWith('M11_archive');
const role=k=>({D05_Ward:'Dmax с классом GFA',D05_plain:'209 признаков без GFA',D05_fixed:'Контроль, seed = 1',D05_GFA:'Ранг по P(BMG)',H:'Основной ориентир',H15:'Контроль охвата',Random:'Случайный выбор'})[k]??'Ориентир';
const rank=id=>priority.indexOf(id)<0?100:priority.indexOf(id);
const sort=(a,b)=>rank(a.model_id)-rank(b.model_id)||a.model_id.localeCompare(b.model_id);
const strict=row=>row.variant==='strict'&&selected(row.model_id);
const complete=r=>['true','1'].includes(String(r.full).toLowerCase());
const byQuality=(a,b)=>Number(complete(b))-Number(complete(a))||sort(a,b);
const summary=await read('summary'), main=summary.filter(strict).sort(byQuality);
const blocked=summary.filter(r=>r.variant==='blocked'&&selected(r.model_id)).sort(byQuality);
const systems=(await read('by_system')).filter(r=>strict(r)||r.variant==='blocked'&&selected(r.model_id))
  .sort((a,b)=>b.variant.localeCompare(a.variant)||sort(a,b));
const labels=(await read('labels')).sort((a,b)=>a.system.localeCompare(b.system)||a.series_id.localeCompare(b.series_id)||b.low-a.low);
const allRecords=await read('predictions');
const predictions=allRecords.filter(strict);
const snapshot=predictions[0].snapshot;
const tabs=['Сводка','Сравнение с Ward','Системы','Прогнозы','Классы','Блокировка','Отбор','Локализация','Воронка','Сравнения','Панели','Измерения','Обучение','Архив Ward'];
const modelsInScope=new Set(main.map(r=>r.model_id));
for (const id of ['D05_Ward','D05_plain','D05_GFA']) assert(modelsInScope.has(id),'Missing '+id);
const h15=main.find(r=>r.model_id==='H15');
const h15limited=!h15||!complete(h15);
const note15=!h15?'В этом расчёте H15 не сравнивается.':h15limited?'Для H15 доступны '+h15.points+' из '+labels.length+' составов. Общего сравнения с H15 нет.':'';
const variant=['variant','Режим',109];
const records={};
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
  sizes[name]=[n,w];records[name]={schema,rows};s.showGridLines=false;
  s.getRange('A1').format.columnWidth=2;
  const font={name:'Helvetica Neue',size:10,color:'#223B46'};
  const top=block(2,1,1,w);
  top.format.borders={bottom:{style:'thin',color:'#75A6A4'}};
  top.format.rowHeight=25;
  s.getRange('B2').values=[[title]];
  s.getRange('B2').format.font={...font,bold:true,size:14,color:'#124F55'};
  s.getRange('B3').values=[[name]];
  s.getRange('B3').format.font={...font,bold:true,color:'#2C716E'};
  s.getRange('B5').values=[[note]];
  s.getRange('B5').format.font={...font,italic:true,color:'#485E69'};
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
    if(n&&f){const data=block(7,j+1,n,1);data.setNumberFormat(f);data.format.horizontalAlignment='right'}
    if(n&&['variant','gfa','obs_id','coverage','train_hash'].includes(k))block(7,j+1,n,1).format.horizontalAlignment='center';
  });
  s.freezePanes.freezeRows(6);s.freezePanes.freezeColumns(2);
  return s;
}
const id=['model_id','Метод',171], sys=['system','Система',125], series=['series','Серия и источник',545];
const count=(key,h,w=95)=>[key,h,w,whole], share=(key,h,w=103)=>[key,h,w,pct], val=(key,h,w=111)=>[key,h,w,mm];
const metrics=[share('C','C'),share('hit2','Hit@2'),val('mae','MAE, мм'),val('best2','Лучший из двух, мм'),val('regret2','Потеря, мм'),val('rmse','RMSE, мм'),val('medae','MedAE, мм'),val('bias','Смещение, мм'),val('mae5','MAE при D ≥ 5, мм',123)];
const coverage=[count('systems','Систем'),count('series','Серий'),count('sources','Источников',120),count('pairs','Пар')];
const sensitivity=[share('C_exact','C без допуска',117),share('C_tol','C с допуском',117),share('hit2_exact','Hit@2 без допуска',120),share('hit2_tol','Hit@2 с допуском',120)];
page('Системы','Ранжирование и прогноз диаметра по системам','by_system.csv. Учтены полные серии с равными весами. Режим strict исключает проверяемую систему, blocked исключает всю панель.',
  [id,sys,...metrics,variant,count('n','Составов'),count('series','Серий'),count('pairs','Пар'),count('right','Верных'),count('wrong','Ошибок'),count('tied','Ничьих'),...sensitivity,['source_group','Источник',375],['lookup','Режим и метод',245]],systems.map(r=>({...r,lookup:r.variant+'|'+r.model_id})));
const coverageFlag=['coverage','Охват',117];
const annotate=r=>({...r,role:role(r.model_id),coverage:complete(r)?'Полный':'Частичный'});
const cols=[id,['role','Роль модели',187],...metrics,coverageFlag,...coverage,count('points','Прогнозов',112),count('complete_points','Составов в расчёте',110),share('micro_C','C по парам')];
const coverageNote=note15||'Пусто, если оценка недоступна.';
const overview=page('Сводка','Модели Ward и ориентиры на панели '+snapshot+' из '+labels.length+' составов',
  'Режим strict. Системы имеют равный вес. Для D05_GFA применимо только ранжирование. '+coverageNote,cols,main.map(annotate));
const strictBlocked=page('Блокировка','Обучение вне всей внешней панели',
  'Режим blocked. До обучения исключены вся панель и её источники. Учитывайте охват при сравнении методов.',cols,blocked.map(annotate));
const sysCol=letter=>"'Системы'!$"+letter+"$7:$"+letter+"$"+(systems.length+6);
function aggregate(sheet,rows) {
  if(!rows.length)return;
  const formulas=rows.map((r,i)=>metrics.map(([key],j)=>{
    const data=sysCol(col(2+j));
    return num(r[key])==null?'':'=AVERAGEIF('+sysCol('Y')+',"'+r.variant+'|"&$B'+(i+7)+','+data+')';
  }));
  sheet.getRange('D7:L'+(6+rows.length)).formulas=formulas;
  sheet.getRange('D7:F'+(6+rows.length)).format.fill='#EFF8F6';
  rows.forEach((r,i)=>{
    if(!complete(r))sheet.getRange('M'+(i+7)).format.fill='#FEF2CF';
    if(r.model_id==='D05_Ward')sheet.getRange('B'+(i+7)+':F'+(i+7)).format.fill='#CDEBE5';
  });
}
aggregate(overview,main);
aggregate(strictBlocked,blocked);
const obs=['obs_id','ID наблюдения',184],formula=['formula','Состав',212],actual=val('low','Dmax, мм');
const subset=main.filter(r=>num(r.mae)!==null).map(r=>r.model_id);
const ranks=['H','negP','H15'].filter(k=>modelsInScope.has(k));
const mmColumn=k=>val(k,k+', мм',Math.max(119,k.length*9+50));
const index=new Map(predictions.map(p=>[p.obs_id+'|'+p.model_id,p]));
assert.equal(index.size,predictions.length);
page('Прогнозы','Прогнозы диаметра и баллы для ранжирования','labels.csv и predictions.csv. Режим strict. Диаметр приведён в мм. Пустые ячейки означают отсутствие прогноза.',
  [sys,formula,actual,obs,...subset.filter(k=>k.startsWith('D05_')).map(mmColumn),share('D05_GFA_score','D05_GFA, P(BMG)',150),...subset.filter(k=>!k.startsWith('D05_')).map(mmColumn),...ranks.map(k=>[k+'_score',k+', балл',159,'0.000000'])],
  labels.map(r=>({...r,...Object.fromEntries([...subset.map(k=>[k,index.get(r.obs_id+'|'+k)?.pred_mm]),...['D05_GFA',...ranks].map(k=>[k+'_score',index.get(r.obs_id+'|'+k)?.score])])})));
const groups=(await read('by_series')).filter(strict).sort(sort);
const classes=await read('classifier');
const labelled=new Set(labels.map(r=>r.obs_id));
assert.equal(labelled.size,labels.length);
const classIndex=new Map(classes.map(r=>[r.obs_id,r]));
assert.equal(classIndex.size,classes.length,'duplicate classifier ID');
for(const r of classes){
  assert(labelled.has(r.obs_id),'unknown classifier ID '+r.obs_id);
  const p=[r.p_BMG,r.p_Ribbon,r.p_None].map(num);
  if(p.every(v=>v===null))continue;
  assert(p.every(v=>v!==null&&v>=-1e-9&&v<=1+1e-9)&&Math.abs(p[0]+p[1]+p[2]-1)<1e-5,'class probabilities '+r.obs_id);
}
const classRows=labels.map(r=>classIndex.get(r.obs_id)??r);
const cl=page('Классы','Вероятности трёх классов стеклообразования',
  'classifier.csv. P(BMG) служит признаком регрессии и отдельным баллом ранжирования. Она не оценивает вероятность Dmax ≥ 5 мм.',
  [sys,formula,obs,share('p_BMG','P(BMG)'),share('p_Ribbon','P(Ribbon)',112),share('p_None','P(None)'),['gfa','Прогноз класса',127],['sd_BMG','Станд. откл. P(BMG)',122,'0.00000'],share('total','Сумма',116)],classRows);
cl.getRange('J7:J'+(classRows.length+6)).formulas=classRows.map((r,i)=>['=IF(COUNT(E'+(7+i)+':G'+(7+i)+')=3,SUM(E'+(7+i)+':G'+(7+i)+'),"")']);
const train=await read('training');
page('Обучение','Состав обучающих и проверочных выборок',
  'training.csv. Отпечаток обозначает обучающие данные модели в данном разбиении. Размеры приведены в записях.',
  [variant,['fold','Разбиение',155],id,count('n_train','Обучение',119),count('n_test','Проверка',116),['train_hash','Отпечаток обучающих данных',604]], train.sort((a,b)=>b.variant.localeCompare(a.variant)||sort(a,b)));
const historical=await read('historical');
const archiveSheet=page('Архив Ward','Контроль метрик по архивным прогнозам Ward et al. (2018)',
  'historical.csv. В LOBO один состав может повторяться. Для Dmax ошибки даны в мм, для ΔTx в К. Эти результаты относятся к данным авторов.',
  [['target','Цель',124],['mode','Проверка',120],count('n','Прогнозов',120),count('formula_strings','Различных записей состава',163),['R','R Пирсона',119,prob],val('MAE','MAE',107),val('RMSE','RMSE',109),count('correct','Верных классов',137),share('class_fraction','Точность',116)],historical);
for (const [i,row] of historical.entries()) {
  if(num(row.correct)!=null)archiveSheet.getRange('J'+(i+7)).formulas=[['=IF(AND(COUNT(D'+(i+7)+',I'+(i+7)+')=2,D'+(i+7)+'>0),I'+(i+7)+'/D'+(i+7)+',"")']];
}
archiveSheet.getRange('B'+(historical.length+8)).values=[['Статья Ward et al. (2018), DOI 10.1016/j.actamat.2018.08.002. Архив MDF, DOI 10.18126/M2662X.']];
archiveSheet.getRange('B'+(historical.length+8)).format.font={name:'Helvetica Neue',italic:true,size:10,color:'#485E69'};
page('Отбор','Две плавки и наблюдаемые лидеры','by_series.csv. Режим strict. Среди равных баллов оставшиеся места распределяются равновероятно.',
  [id,sys,count('leaders','Лидеров'),count('observed','Опытов'),count('covered','Прогнозов',116),...metrics.slice(0,2),...metrics.slice(3,5),['measured','Лидеры по Dmax',405],['fixed','Выбраны обязательно',227],count('slots','Осталось мест'),['boundary','Равные баллы на границе',600],series],groups);
const primary=r=>+r.cells===40000&&+r.threshold===5&&+r.q===.2&&r.mode==='area';
const measures=[share('R','R, хорошие'),share('U','U, все'),share('F','F, прочие'),share('R_minus_U','R − U'),share('R_minus_F','R − F')];
page('Локализация','Сохранение опытов с Dmax ≥ 5 мм','area.csv. 20% площади, 40 000 ячеек. Для серий без хороших опытов R не определена. Разности приведены для смешанных серий.',
  [id,sys,count('n','Опытов'),count('good','D ≥ 5 мм'),...measures,share('area1','Центр 1'),share('area2','Центр 2'),share('intersection','Пересечение',125),share('union','Объединение',131),series],
  (await read('area')).filter(r=>primary(r)&&selected(r.model_id)&&(!r.variant||r.variant==='strict')).sort((a,b)=>sort(a,b)||b.good-a.good));
const funnel=(await read('funnel')).filter(r=>selected(r.filter)&&(+r.q===.2||(+r.q===1&&r.filter==='H')));
page('Воронка','Двухэтапный отбор из списка кандидатов','funnel.csv. Бюджет 20% списка, минимум два состава. Для H также показан контроль при 100%. Потери второго этапа дополнительные.',
  [['filter','Фильтр',198],sys,['second','Второй этап',198],['selected_model','Метод отбора',198],share('q','Бюджет'),count('n','На входе'),count('kept','Осталось'),share('fraction','Доля'),share('hit2','Hit@2'),val('best2_mm','Лучший D, мм'),val('regret2_mm','Потеря, мм'),share('loss_good1','Потеря хороших 1',125),share('loss_good2_extra','Потеря хороших 2',125),share('loss_leader1','Потеря лидеров 1',125),share('loss_leader2_extra','Потеря лидеров 2',125),['mc_se','Ошибка МК',123,prob],['status','Статус',190],series],funnel.sort((a,b)=>rank(a.filter)-rank(b.filter)));
const comparison=[['reference','Базовый метод',148],['other','Соперник',187],variant,['metric','Метрика',106],['unit','Блок',143],count('n','Блоков'),val('effect','Эффект'),val('lo','Нижняя 95%'),val('hi','Верхняя 95%'),count('wins','Побед'),count('losses','Поражений',116),count('ties','Ничьих'),['p_sign','p знаков',108,prob],['p_holm','p Холма',108,prob]];
const compare=rows=>rows.filter(r=>['strict','blocked'].includes(r.variant)&&selected(r.other)&&selected(r.reference)
    &&(!h15limited||![r.reference,r.other].includes('H15'))).sort((a,b)=>b.variant.localeCompare(a.variant)
    ||rank(a.reference)-rank(b.reference)||rank(a.other)-rank(b.other)||a.other.localeCompare(b.other)||b.unit.localeCompare(a.unit));
page('Сравнение с Ward','Парные эффекты на общих сериях с моделями Ward',
  'ward_paired.csv. Эффект выше нуля в пользу базового метода. C и Hit@2 даны в долях, MAE и потери в мм. '+note15,
  comparison,compare(await read('ward_paired')));
page('Сравнения','Парные эффекты на общих сериях для H и negP',
  'paired.csv. Эффект выше нуля в пользу базового метода. C и Hit@2 даны в долях, MAE и потери в мм. '+note15,
  comparison,compare(await read('paired')));

page('Панели','Сравнения на подмножествах','panels.csv. common обозначает общее пересечение. Строки с различным охватом требуют парного сравнения на общих сериях.',
  [['panel','Подмножество',195],id,coverageFlag,...coverage,count('complete_points','Составов'),...metrics],(await read('panels')).filter(strict).map(annotate));

page('Измерения','Экспериментальные данные и источники','labels.csv. Исходные доли x₁, x₂ и x₃ соответствуют порядку элементов в названии системы. Идентификатор связывает запись с листом «Прогнозы».',
  [sys,formula,actual,obs,...['x1','x2','x3'].map(k=>share(k,k)),['method','Метод получения',230],['source_group','Группа источников',378],['doi','DOI',350],['page','Страница',100],['location','Позиция',222],['series_id','Серия',575]],labels);
function verify(book){
  for(const [tabName,rows] of [['Сводка',main],['Блокировка',blocked]]){
    if(!rows.length)continue;
    const area=book.worksheets.getItem(tabName).getRange('D7:L'+(rows.length+6));
    const values=area.values, expressions=area.formulas;
    rows.forEach((r,i)=>metrics.forEach(([k],j)=>{
      const x=num(r[k]), y=values[i][j];
      assert(x==null?(y==null||y===''):(typeof y==='number'&&Math.abs(x-y)<1e-10&&expressions[i][j]?.includes('AVERAGEIF')),r.model_id+' '+r.variant+' '+k+' expected '+x+' got '+y);
    }));
  }
  const rates=book.worksheets.getItem('Архив Ward').getRange('J7:J'+(historical.length+6)).values;
  historical.forEach((r,i)=>assert(num(r.class_fraction)==null?num(rates[i][0])==null:Math.abs(rates[i][0]-num(r.class_fraction))<1e-10,'accuracy '+r.mode));
  const total=book.worksheets.getItem('Классы').getRange('J7:J'+(classRows.length+6)).values;
  classRows.forEach((r,i)=>assert(num(r.p_BMG)==null?num(total[i][0])==null:Math.abs(total[i][0]-1)<1e-5,'sum '+r.obs_id));
  for(const [idx,name] of tabs.entries()){
    const sheet=book.worksheets.getItemAt(idx);
    assert.equal(sheet.name,name);
    const {schema,rows}=records[name];
    assert.equal(sheet.getRange('B3').values[0][0],name);
    if(!rows.length)continue;
    for(const i of [0,Math.floor(rows.length/2),rows.length-1]){
      const values=sheet.getRangeByIndexes(i+6,1,1,schema.length).values[0];
      schema.forEach(([key,,,fmt],j)=>{
        if(key==='total')return;
        const x=fmt?num(rows[i][key]):txt(rows[i][key]), y=values[j];
        assert(x==null?(y==null||y===''):fmt?(typeof y==='number'&&Math.abs(x-y)<1e-9):x===y,name+' row '+i+' '+key+' expected '+x+' got '+y);
      });
    }
  }
}
wb.recalculate();
verify(wb);
const file=await SpreadsheetFile.exportXlsx(wb);
await file.save(dest);
console.log('Saved',dest,sizes);
const test=await SpreadsheetFile.importXlsx(await FileBlob.load(dest));
verify(test);
assert(main.length>0&&systems.length>0);
const first=test.worksheets.getItem('Системы').getRange('D'+(7+systems.findIndex(r=>strict(r)&&r.model_id===main[0].model_id&&num(r.C)!=null)));
const initial=first.values[0][0];
first.values=[[initial+.01]];
test.recalculate();
assert(Math.abs(test.worksheets.getItem('Сводка').getRange('D7').values[0][0]-Number(main[0].C))>1e-8);
first.values=[[initial]];test.recalculate();verify(test);
const firstClass=test.worksheets.getItem('Классы');
const p=firstClass.getRange('E7'), initialP=p.values[0][0];
if(num(initialP)!=null){
  p.values=[[null]];test.recalculate();assert.equal(num(firstClass.getRange('J7').values[0][0]),null);
  p.values=[[0]];test.recalculate();assert(Math.abs(firstClass.getRange('J7').values[0][0]+initialP-1)<1e-5);
  p.values=[[initialP]];test.recalculate();verify(test);
}
console.log('Reopened, recalculated and verified against summary.csv');
console.log((await wb.inspect({kind:'table',range:'Сводка!B6:F9',include:'values,formulas',tableMaxRows:4,tableMaxCols:5,maxChars:650})).ndjson);
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:5},maxChars:450})).ndjson);
for(const [i,name] of tabs.entries()){
  const preview=await wb.render({sheetName:name,range:'A1:'+col(Math.min(sizes[name][1]-1,15))+(name==='Архив Ward'?15:13),scale:.85,format:'png'});
  await fs.writeFile(path.join(proof,i+'.png'),new Uint8Array(await preview.arrayBuffer()));
}
const diagnostics=dest+'.inspect.ndjson';
if(await fs.stat(diagnostics).catch(()=>null))await fs.rename(diagnostics,path.join(proof,path.basename(diagnostics)));
