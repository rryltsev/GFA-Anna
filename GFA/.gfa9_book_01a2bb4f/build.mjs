import fs from 'node:fs/promises';
import assert from 'node:assert/strict';
import {Workbook,SpreadsheetFile,FileBlob} from '@oai/artifact-tool';
const d=JSON.parse(await fs.readFile('typed.json','utf8'));
const dir='../GFA_Benchmark/round9/outputs/01a2bb4f-4ed9-7680-9f3a-28c2d497a258';
const file=dir+'/GFA_Dmax_H15.xlsx';
await fs.mkdir(dir,{recursive:true});
const font='Helvetica Neue',navy='#19394F',teal='#046559',steel='#435E71',ice='#E1EFF4',coral='#8A4D18',pale='#E4F3EF',faint='#C5D7DF';
const wb=Workbook.create({defaultFont:font});
const tabs=['Итог','Системы','Варианты','Интервалы','Фазы','Статьи','Dmax','Резерв','Отбор'];
const [s,sys,variants,intervals,phases,papers,main,res,groups]=tabs.map(x=>wb.worksheets.add(x));
const range=(t,x)=>t.getRange(x),col=i=>String.fromCharCode(65+i);
const cell=(t,c,v)=>{range(t,c).values=[[v]]},fx=(t,c,e)=>{range(t,c).formulas=[['='+e]]};
const f=(t,c)=>range(t,c).format;
const fmtn='0.0000',fmtp='0.00%',fmtx='0.00%',fmtd='0.0',fmtk='0.00',fmtc='#,##0';
const targets=[],recs=[];
function height(row,widths,margin=14) {
 const lines=row.map((e,i)=>{
   const v=String(e?.label??e??'');if(!v||typeof e==='number')return 1;
   const cap=Math.max(5,Math.floor((widths[i]-margin)/8.35));let total=1,x=0;
   for (const w of v.split(/\s+/)){if(x&&x+1+w.length>cap){total++;x=0}
      x+=(x?1:0)+w.length;
      if(x>cap){total+=Math.floor((x-1)/cap);x=((x-1)%cap)+1;}
   }return total
 });
 return Math.min(495,Math.max(28,Math.max(...lines)*19+12));
}
function data(t,name,arr,titles,widths,formats,lock=1){
 const headers=titles.split('|'),last=col(headers.length-1),end=arr.length+1,addr='A1:'+last+end;
 assert.equal(headers.length,widths.length);assert(arr.every(x=>x.length===headers.length));
 t.showGridLines=true;
 const r=range(t,addr);
 r.values=[headers,...arr.map(row=>row.map(v=>v?.url?v.label:v))];
 const table=t.tables.add(addr,true,name);
 table.showFilterButton=true;table.style='TableStyleLight1';
 r.format.font={name:font,size:10,color:navy};r.format.wrapText=true;r.format.verticalAlignment='center';
 for(let i=0;i<headers.length;i++){
  const l=col(i),body=range(t,l+'2:'+l+end);
  f(t,l+'1').columnWidthPx=widths[i];body.format.horizontalAlignment=formats[l]?'right':(['Допуск H15','Допуск','Приоритет','Оригинал','Ссылка','Метод','Граница, мм','Новая за ночь','Задача'].includes(headers[i])?'center':'left');
  if(formats[l])body.setNumberFormat(formats[l]);
 }
 for(let j=0;j<arr.length;j++){
  const k=j+2,b=f(t,'A'+k+':'+last+k);
  b.fill=j%2?'#F2F7FA':'#FFFFFF';b.rowHeightPx=height(arr[j],widths);
  for(let i=0;i<arr[j].length;i++){
    const v=arr[j][i];if(!v?.url)continue;
    const a=col(i)+k,expr='HYPERLINK("'+v.url+'","'+v.label+'")';
    fx(t,a,expr);f(t,a).font={name:font,size:10,color:'#005F9E',underline:'single'};
    targets.push([t.name,a,expr,v.label]);
  }
 }
 const head=f(t,'A1:'+last+'1');head.fill=ice;head.rowHeightPx=Math.max(46,height(headers,widths,36));
 head.font={name:font,color:navy,bold:true,size:10};head.verticalAlignment='center';head.horizontalAlignment='center';
 head.borders={bottom:{style:'thin',color:'#8DADB9'}};
 t.freezePanes.freezeRows(1);if(lock)t.freezePanes.freezeColumns(lock);
 recs.push({t,arr,headers,addr});
}
data(main,'RodObservations',d.obs,'Система|Состав, ат.%|Dmax, мм|Доля 1|Доля 2|Доля 3|Метод|Оригинал|Место в источнике|Проверка отбора|Примечание|Код наблюдения',
[124,206,108,100,100,100,198,119,311,205,453,190],{C:fmtd,D:fmtx,E:fmtx,F:fmtx},2);
data(sys,'TernarySystems',d.systems,'Система|Составов|Пар|Мин., мм|Макс., мм|Допуск H15|C (W)|C (−P)|C (H)|C (RF)|Hit@2 (W)|Hit@2 (−P)|Hit@2 (H)|Hit@2 (RF)|Случайный Hit@2|Статья или патент|Составы с максимальным Dmax, ат.%',
[131,111,92,103,107,116,105,106,105,106,124,123,120,120,133,317,425],{B:fmtc,C:fmtc,D:fmtd,E:fmtd,G:fmtn,H:fmtn,I:fmtn,J:fmtn,K:fmtp,L:fmtp,M:fmtp,N:fmtp,O:fmtp});
for(let j=2;j<=10;j++) fx(sys,'B'+j,'COUNTIFS(\'Dmax\'!$A$2:$A$121,A'+j+',\'Dmax\'!$C$2:$C$121,">0")');
data(variants,'ScenarioScores',d.cases,'Условия отбора|Систем|Источников|Составов|Пар|C (W)|C (−P)|C (H)|C (RF)|Hit@2 (W)|Hit@2 (−P)|Hit@2 (H)|Hit@2 (RF)|Случайный Hit@2|Код варианта',
[300,102,138,114,80,104,104,104,104,120,120,120,120,151,214],{B:fmtc,C:fmtc,D:fmtc,E:fmtc,F:fmtn,G:fmtn,H:fmtn,I:fmtn,J:fmtp,K:fmtp,L:fmtp,M:fmtp,N:fmtp,O:fmtp});
data(intervals,'BootstrapIntervals',d.interval,'Выборка|Единица повторного отбора|Метод A|Метод B|Метрика|Групп|A минус B|Квантиль 2,5%|Квантиль 97,5%|Число выборок',
[140,224,114,114,122,96,124,127,127,155],{F:fmtc,G:fmtn,H:fmtn,I:fmtn,J:fmtc},2);
data(phases,'CrystalCoverage',d.phase,'Система|Допуск H15|Материал|Изотерма, K|Составов|Пар|C (H)|C (H15)|Hit@2 (H)|Hit@2 (H15)|Охват и ограничения|Ссылка|Место в источнике|Результат проверки вариантов фаз|Условия фазового исследования',
[119,118,216,124,110,91,101,106,122,123,402,127,272,424,330],{D:fmtk,E:fmtc,F:fmtc,G:fmtn,H:fmtn,I:fmtp,J:fmtp});
data(papers,'ReadingQueue',d.articles,'№|Приоритет|Задача|Система|DOI|Публикация|Что проверить в тексте|Новая за ночь',
[83,158,95,163,281,345,485,123],{A:'00'},1);
range(papers,'B2:B87').conditionalFormats.addCustom('=$B2="Первая очередь"',{fill:'#FCE9CE',font:{bold:true,color:coral}});
data(res,'NightReserve',d.reserve,'Система|Состав, ат.%|Свидетельство|Dmax, мм|Граница, мм|Образец, мм|Серия|Ссылка|Место в источнике|Ограничение|Этап',
[125,219,151,110,159,118,269,124,330,470,86],{D:fmtd,F:fmtd,K:'00'},2);
data(groups,'ProtocolReview',d.groups,'Система|Серия|Составов|Чисел|Границ|Образцов|Неравных пар|Не хватает до пяти|Допуск',
[126,314,119,97,102,122,127,120,122],{C:fmtc,D:fmtc,E:fmtc,F:fmtc,G:fmtc,H:fmtc},2);
for(let j=2;j<=58;j++){
 const both="'Резерв'!$A$2:$A$87,$A"+j+",'Резерв'!$G$2:$G$87,$B"+j;
 fx(groups,'C'+j,'COUNTIFS('+both+')');
 fx(groups,'D'+j,'COUNTIFS('+both+',\'Резерв\'!$D$2:$D$87,">0")');
 fx(groups,'E'+j,'COUNTIFS('+both+',\'Резерв\'!$C$2:$C$87,"Граница")');
 fx(groups,'F'+j,'COUNTIFS('+both+',\'Резерв\'!$F$2:$F$87,">0")');
 fx(groups,'H'+j,'MAX(0,5-D'+j+')');
 fx(groups,'I'+j,'IF(AND(D'+j+'>=5,G'+j+'>=3),"да","нет")');
}
s.showGridLines=false;s.tabColor='#056457';
const whole=f(s,'A1:H33');whole.font={name:font,size:10,color:navy};whole.verticalAlignment='center';whole.rowHeightPx=24;
[19,246,132,147,141,130,136,130].forEach((w,i)=>{f(s,col(i)+'1').columnWidthPx=w});
f(s,'A1').columnWidth=2;
function line(row,txt){cell(s,'B'+row,txt);f(s,'B'+row).horizontalAlignment='left';}
line(2,'Критический диаметр тройных металлических стёкол');f(s,'B2').font={name:font,size:14,bold:true,color:navy};
f(s,'B2:H2').borders={bottom:{style:'thin',color:'#8EB6C7'}};f(s,'B2').rowHeightPx=36;
line(3,'Итог');f(s,'B3').font.color=steel;cell(s,'H3','29.12.2026');f(s,'H3').horizontalAlignment='right';f(s,'H3').font.color=steel;
for(const r of [1,4,6,10,12,19,21,25,27])f(s,'B'+r).rowHeightPx=9;
function band(r,text){
 cell(s,'A'+r,'x');f(s,'A'+r).font.color=faint;line(r,text);
 const b=f(s,'B'+r+':H'+r);b.fill=pale;b.borders={preset:'outside',color:'#B4D7CE',style:'thin'};b.font={name:font,bold:true,size:10,color:teal};b.rowHeightPx=27;
}
function head(r,u){
 const x=range(s,'B'+r+':H'+r);x.values=[u];x.format.fill=ice;x.format.horizontalAlignment='center';x.format.rowHeightPx=28;x.format.font={name:font,bold:true,color:navy,size:10};
}
band(5,'Отбор по численным Dmax');head(7,['Выборка','Систем','Источников','Составов','Неравных пар','Цель','Не хватает']);
const scenario=(l,code)=>`SUMIFS('Варианты'!${l}2:${l}14,'Варианты'!$O$2:$O$14,"${code}")`;
line(8,'Основная');line(9,'Без патента Mg–Yb–Zn');
fx(s,'C8',"COUNTA('Системы'!A2:A10)");fx(s,'D8',scenario('C','all'));fx(s,'E8',"SUM('Системы'!B2:B10)");fx(s,'F8',"SUM('Системы'!C2:C10)");cell(s,'G8',15);fx(s,'H8','MAX(0,G8-C8)');
for(const [i,l]of [...'BCDE'].entries())fx(s,col(i+2)+'9',scenario(l,'no_patent'));
fx(s,'G9','G8');fx(s,'H9','MAX(0,G9-C9)');
f(s,'C8:H9').horizontalAlignment='right';f(s,'B8:H8').font.bold=true;f(s,'H8:H9').font.color=coral;
band(11,'Ранжирование внутри систем');
head(13,['Метод','C','Hit@2','C без патента','Hit@2 без него','ΔC к −P','ΔHit@2 к −P']);
const labels=['Секторный критерий W','Исходный критерий −P','Критерий H','Случайный лес RF','Случайный выбор'];
for(const [i,label] of labels.entries()){
 const r=14+i;line(r,label);
 if(i<4){
  fx(s,'C'+r,"AVERAGE('Системы'!"+col(i+6)+'2:'+col(i+6)+'10)');
  fx(s,'D'+r,"AVERAGE('Системы'!"+col(i+10)+'2:'+col(i+10)+'10)');
  fx(s,'E'+r,scenario(col(i+5),'no_patent'));fx(s,'F'+r,scenario(col(i+9),'no_patent'));
 }else{cell(s,'C18',0.5);fx(s,'D18',"AVERAGE('Системы'!O2:O10)");fx(s,'E18','C18');fx(s,'F18',scenario('N','no_patent'));}
 fx(s,'G'+r,'C'+r+'-C$15');fx(s,'H'+r,'D'+r+'-D$15');
}
f(s,'C14:H18').horizontalAlignment='right';
for(const l of ['C','E','G'])range(s,l+'14:'+l+'18').setNumberFormat(l==='G'?'+0.0000;-0.0000;0.0000':fmtn);
for(const l of ['D','F','H'])range(s,l+'14:'+l+'18').setNumberFormat(l==='H'?'+0.00%;-0.00%;0.00%':fmtp);
f(s,'B18:H18').font.italic=true;f(s,'B18:H18').font.color=steel;
band(20,'Учёт кристаллических фаз');
head(22,['Ветвь','Систем','Составов','Пар','C (H)','C (H15)','ΔC к H']);
line(23,'B–Co–W при 1273 K');
fx(s,'C23',`COUNTIFS('Фазы'!B2:B10,"да")`);
for(const [i,l] of [...'EFGH'].entries())fx(s,col(i+3)+'23',`SUMIFS('Фазы'!${l}2:${l}10,'Фазы'!B2:B10,"да")`);
fx(s,'H23','G23-F23');range(s,'F23:H23').setNumberFormat(fmtn);f(s,'C23:H23').horizontalAlignment='right';
line(24,'Для H15 принято одно полное сечение. По Hit@2 обе оценки на B–Co–W равны нулю. Вывод на другие системы не переносится.');
f(s,'B24').font.italic=true;
band(26,'Ночной резерв и запросы');
head(28,['Наблюдения','Всего','Чисел','Границ','Размеров','Серий','Допущено']);
line(29,'Новые номиналы');
fx(s,'C29',"COUNTA('Резерв'!B2:B87)");fx(s,'D29',"COUNT('Резерв'!D2:D87)");fx(s,'E29',"COUNTA('Резерв'!E2:E87)");fx(s,'F29',"COUNT('Резерв'!F2:F87)");fx(s,'G29',"COUNTA('Отбор'!B2:B58)");fx(s,'H29',"COUNTIFS('Отбор'!I2:I58,\"да\")");f(s,'C29:H29').horizontalAlignment='right';
line(30,'Статьи в очереди');fx(s,'C30',"COUNT('Статьи'!A2:A87)");cell(s,'D30','Приоритетных');fx(s,'E30',"COUNTIFS('Статьи'!B2:B87,\"Первая очередь\")");cell(s,'F30','Добавлено');fx(s,'G30',"COUNTIFS('Статьи'!H2:H87,\"да\")");
for(const l of ['D','F'])f(s,l+'30').horizontalAlignment='center';
for(const l of ['C','E','G'])f(s,l+'30').horizontalAlignment='right';
line(31,'В одной серии нужно хотя бы пять составов с Dmax стержня и три пары с разными Dmax. В резерве одно число приблизительное.');
line(32,'C — доля правильно упорядоченных пар. Hit@2 — вероятность найти максимум двумя попытками. Каждая система имеет равный вес.');
line(33,'На листе Dmax нормированные доли идут в порядке элементов в названии системы. Исходные номиналы сохранены в ат.%.');
f(s,'B31:H33').font={name:font,size:10,italic:true,color:steel};
wb.recalculate();
const output=await SpreadsheetFile.exportXlsx(wb);await output.save(file);
console.log('Exported',file);
const saved=await SpreadsheetFile.importXlsx(await FileBlob.load(file));
const inspect=await saved.inspect({kind:'table',range:'Итог!B7:H9',include:'values,formulas',tableMaxRows:3,tableMaxCols:7,maxChars:640});console.log(inspect.ndjson);
const err=await saved.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:6},maxChars:460});console.log(err.ndjson);
const at=(n,a)=>saved.worksheets.getItem(n).getRange(a);
let mismatches=[];
for(const [ind,name]of tabs.entries())assert.equal(saved.worksheets.getItemAt(ind).name,name);
for(const [name,a,expr,v]of targets){
 const x=at(name,a);if(x.formulas[0][0]!=='='+expr||x.values[0][0]!==v)mismatches.push([name,a,x.formulas[0][0],x.values[0][0],expr,v])
}
console.log('Hyperlinks',targets.length,'unexpected',mismatches.length,mismatches.slice(0,1));
for(const [i,t]of tabs.entries()){
 const rect=['A1:H33','A1:K5','A1:I5','A1:J5','A1:O5','A1:G4','A1:J5','A1:I6','A1:I6'][i];
 const img=await wb.render({sheetName:t,range:rect,scale:i===0?1:0.78,format:'png'});
 await fs.writeFile('proof'+i+'.png',new Uint8Array(await img.arrayBuffer()));
}
assert.equal(mismatches.length,0);
for(const {t,arr,headers,addr} of recs){
 const data=at(t.name,addr).values;
 assert.equal(arr.length+1,data.length);
 assert.deepEqual(headers,data[0]);
 arr.forEach((r,i)=>r.forEach((v,j)=>{
  const z=data[i+1][j],a=v?.url?v.label:v;
  assert(a===z||a==null&&z==null||typeof a==='number'&&typeof z==='number'&&Math.abs(z-a)<1e-9,[t.name,i,j,z,a].join('/'))
 }));
}
for (const [loc,x]of Object.entries({C8:9,D8:7,E8:120,F8:641,G8:15,H8:6,C9:8,D9:6,E9:104,F9:602,H9:7,C23:1,D23:17,E23:82,F23:39/82,G23:38/82,H23:-1/82,C29:86,D29:13,E29:37,F29:36,G29:57,H29:0,C30:86,E30:7,G30:57}))assert(Math.abs(at('Итог',loc).values[0][0]-x)<1e-9,loc);
for(let j=0;j<4;j++)for(const [l,idx,c]of [['C',0,5],['D',0,9],['E',1,5],['F',1,9]])assert(Math.abs(at('Итог',l+(14+j)).values[0][0]-d.cases[idx][c+j])<1e-10);
const test=at('Dmax','C2'),bak=test.values[0][0];
for(const x of [null,0,bak]){test.values=[[x]];saved.recalculate();assert.equal(at('Итог','E8').values[0][0],x===bak?120:119);}
const origRes=at('Резерв','D5').values[0][0];
at('Резерв','D5').values=[[null]];saved.recalculate();assert.equal(at('Итог','D29').values[0][0],12);assert.equal(at('Отбор','D2').values[0][0],0);
at('Резерв','D5').values=[[origRes]];saved.recalculate();assert.equal(at('Итог','D29').values[0][0],13);assert.equal(at('Отбор','D2').values[0][0],1);
const p=at('Статьи','B2');p.values=[['Вторая очередь']];saved.recalculate();assert.equal(at('Итог','E30').values[0][0],6);
console.log('All rows, bounded counts, scores, links and in-memory tests verified.');

