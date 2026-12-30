import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import assert from 'node:assert/strict';
import {Workbook,SpreadsheetFile,FileBlob} from '@oai/artifact-tool';
const here=path.dirname(fileURLToPath(import.meta.url));
const root=path.join(here,'..','GFA_Benchmark','round10');
const bookPath=path.join(root,'Анализ_статей.xlsx');
const wb=Workbook.create({defaultFont:'Helvetica Neue'});
const palette={navy:'#19394F',teal:'#046559',ice:'#E1EFF4',pale:'#E4F3EF',heat:'#FCE9CE',coral:'#8A4D18',stripe:'#F2F7FA'};
const font='Helvetica Neue',col=i=>String.fromCharCode(i+65);
const checks=[],links=[];
const int='#,##0',fmt='0.0000',hit='0.00%',sig='0.000E+00',pct='0.0000%',vol='0.00',rho='0.000',dm='0.0',signed='+0.0000;-0.0000;0.0000';
const DOI=v=>({url:'https://doi.org/'+v,label:v});
const HLink=(v,u)=>({url:u,label:v});
function csvRows(buf){
 // Semicolon-separated UTF-8, quoted fields, doubled quotes, embedded newlines and decimal commas.
 let text=buf.replace(/^\uFEFF/,'').replaceAll('\r\n','\n'),col='',row=[],rows=[],quoted=false;
 for(let i=0;i<text.length;i++){
  const ch=text[i];
  if(ch==='"'){
   if(quoted&&text[i+1]==='"'){col+='"';i++}else quoted=!quoted;
  }else if(!quoted&&ch===';'){row.push(col);col=''}
  else if(!quoted&&ch==='\n'){row.push(col);col='';rows.push(row);row=[]}
  else col+=ch;
 }
 if(col.length||row.length)rows.push([...row,col]);
 assert(!quoted&&rows.every(row=>row.length===rows[0].length));
 return rows;
}
function height(row,widths,margin=14){
 const required=row.map((e,i)=>{
  const v=String(e?.label??e??'');if(!v||typeof e==='number')return 1;
  const cap=Math.max(5,Math.floor((widths[i]-margin)/8.35));let total=0;
  for(const part of v.split(/\r?\n/)){
   let x=0;total++;
   for(const w of part.split(/\s+/)){
    if(x&&x+1+w.length>cap){total++;x=0}
    x+=(x?1:0)+w.length;
    if(x>cap){total+=Math.floor((x-1)/cap);x=((x-1)%cap)+1}
   }
  }
  return total;
 });
 return Math.min(512,Math.max(26,Math.max(...required)*19+10));
}
function mark(range,rule,soft=false){
 const format=soft?{fill:palette.pale,font:{bold:true,color:palette.teal}}:{fill:palette.heat,font:{bold:true,color:palette.coral}};
 range.conditionalFormats.addCustom(rule,format);
}
async function data(name,tableName,filename,total,titles,widths,formats,lock,preview,opt={}){
 const raw=await fs.readFile(path.join(root,filename+'.csv'),'utf8');
 const [fields,...lines]=csvRows(raw);
 const headers=titles.split('|'),last=col(headers.length-1),end=total+1,addr='A1:'+last+end;
 assert.equal(lines.length,total,filename);
 assert.equal(headers.length,widths.length,filename);
 assert.equal(fields.length,headers.length,filename);
 const rows=lines.map(row=>row.map((v,i)=>{
  if(!v)return null;
  const l=col(i);
  if(opt.series===l&&v.includes('|'))return v;
  if(formats[l]){
   const n=Number(v.replace(',','.'));assert(Number.isFinite(n),[filename,fields[i],v].join('/'));return n;
  }
  if(opt.links?.[l])return opt.links[l](v,row);
  assert(!v.startsWith('='),v);return v;
 }));
 const sh=wb.worksheets.add(name),r=sh.getRange(addr);
 sh.showGridLines=true;
 const vals=rows.map(row=>row.map(v=>v?.url?v.label:v));
 r.values=[headers,...vals];
 const tab=sh.tables.add(addr,true,tableName);tab.showFilterButton=true;tab.style='TableStyleLight1';
 r.format.font={name:font,size:10,color:palette.navy};
 r.format.wrapText=true;r.format.verticalAlignment='center';
 headers.forEach((txt,i)=>{
  const l=col(i),body=sh.getRange(l+'2:'+l+end);
  sh.getRange(l+'1').format.columnWidthPx=widths[i];
  body.format.horizontalAlignment=formats[l]?'right':opt.center?.includes(l)?'center':'left';
  if(formats[l])body.setNumberFormat(formats[l]);
 });
 rows.forEach((row,j)=>{
  const k=j+2,b=sh.getRange('A'+k+':'+last+k).format;
  b.fill=j%2?palette.stripe:'#FFFFFF';b.rowHeightPx=height(row,widths);
  row.forEach((v,i)=>{
   if(!v?.url)return;
   const a=col(i)+k,rg=sh.getRange(a);
   const clean=s=>s.replaceAll('"','""');
   assert((/^https?:\/\//.test(v.url)||/^\.\.\/papers-new-2\/\d+\.pdf$/.test(v.url))&&v.url.length<256,v.url);
   const expr='=HYPERLINK("'+clean(v.url)+'","'+clean(v.label)+'")';
   rg.formulas=[[expr]];rg.format.font={name:font,size:10,color:'#005F9E',underline:'single'};
   links.push([name,a,expr,v.label])
  })
 });
 const head=sh.getRange('A1:'+last+'1').format;
 head.fill=palette.ice;head.rowHeightPx=Math.max(48,height(headers,widths,36));
 head.font={name:font,color:palette.navy,bold:true,size:10};head.verticalAlignment='center';head.horizontalAlignment='center';
 head.borders={bottom:{style:'thin',color:'#8DADB9'}};
 sh.freezePanes.freezeRows(1);sh.freezePanes.freezeColumns(lock);
 for(const [field,condition,soft]of opt.mark||[])mark(sh.getRange(field+'2:'+field+end),condition,soft);
 checks.push({name,tableName,headers,vals,addr,lock,preview});
 return sh;
}
await data('Реестр','PaperRegistry','Реестр',84,
 '№|Приоритет|Ветка|Система|Результат|Решение|Место в статье|Страниц|Сверено визуально, с. PDF|DOI|Статья|PDF',
 [75,176,98,168,473,388,290,111,162,342,414,217],
 {A:int,H:int},1,'A1:F5',{center:'CI',links:{J:DOI,L:v=>HLink(v,v)},mark:[['B','=$B2="Первая очередь"']]});
await data('Резерв','ReserveEvidence','Резерв',12,
 'Система|Состав, ат.%|Численный Dmax, мм|№ PDF|Что изменилось|Прежде|Метод|Место в статье|DOI|Составов в работе|Неравных пар в работе|Номиналов R8–10 без разделения протоколов',
 [127,317,151,100,190,214,330,325,403,148,148,239],
 {C:dm,D:int,J:int,K:int,L:int},2,'A1:G7',
 {center:'E',links:{I:v=>HLink(v,v)},mark:[['E','=$E2="дополнение резерва"',true],['E','=$E2="уточнение предела"']]});
await data('Dmax','RodEvidence','Dmax_аудит',277,
 '№|Система|Состав, ат.%|Вид|Dmax, мм|Граница, мм|Размер образца, мм|Другое|Метод|Допуск|Место в статье|Комментарий|DOI',
 [78,140,316,141,116,134,151,270,305,231,291,400,340],
 {A:int,E:dm,G:'0.0#'},3,'A1:I6',{series:'G',center:'BDF',links:{M:DOI},mark:[['E','=AND(COUNT(E2)>0,LEFT($J2,9)="вне маски")',true]]});
await data('Метрики','PairResults','Метрики',60,
 'Система|Метод|Вариант|Составов|Пар|Верных пар|Ничьих|C|Hit@2',
 [138,100,241,114,94,119,108,108,112],{D:int,E:int,F:int,G:int,H:fmt,I:hit},1,'A1:I7',
 {center:'B',mark:[['A','=$A2="среднее 9"',true]]});
await data('Сценарии H15','PhaseScenarios','Сценарии_H15',112,
 'Охват|Система|Сценарий|Источник|Условия|Узлов сетки|Координат|Метод|Составов|Пар|C исходное|Hit@2 исходное|Верных пар|Ничьих|C с фазами|Hit@2 с фазами|ΔC, п. п.|Изменений порядка|Макс. невязка',
 [130,127,157,111,350,111,128,103,115,94,107,126,114,107,108,130,108,132,138],
 {F:int,G:int,I:int,J:int,K:fmt,L:hit,M:int,N:int,O:fmt,P:hit,Q:signed,R:int,S:sig},2,'A1:K6',{center:'DH'});
await data('Устойчивость','StabilityTests','Устойчивость',69,
 'Система|Сценарий|Выборка|Составов|Пар|C (H)|Hit@2 (H)|Баллы H|Ранг лучшего Dmax (H)|C (R9)|Hit@2 (R9)|Баллы R9|Ранг лучшего Dmax (R9)|C (R10)|Hit@2 (R10)|Баллы R10|Ранг лучшего Dmax (R10)',
 [124,161,231,119,94,106,123,111,146,106,125,121,149,106,131,126,151],
 {D:int,E:int,F:fmt,G:hit,H:dm,I:int,J:fmt,K:hit,L:dm,M:int,N:fmt,O:hit,P:dm,Q:int},3,'A1:L6',
 {mark:[['C','=$C2="все"',true],['C','=$C2="без максимума"']]});
await data('Смена порядка','PairChanges','Смена_порядка',152,
 'Система|Сценарий|Состав A, ат.%|Состав B, ат.%|Dmax A, мм|Dmax B, мм|Балл пары R9|Балл пары R10|Изменение балла',
 [122,160,212,212,124,124,139,145,148],
 {E:dm,F:dm,G:dm,H:dm,I:'+0.0;-0.0;0.0'},2,'A1:I7',
 {mark:[['I','=I2<0'],['I','=I2>0',true]]});
await data('Фазовые анализы','PhaseAssays','Анализы_фаз',754,
 '№ PDF|С. PDF|Таблица|Температура|Порядок элементов|Сплав|Вид состава|a1, ат.%|a2, ат.%|a3, ат.%|Фаза|x1, ат.%|x2, ат.%|x3, ат.%|Сумма фазы, ат.%|Отклонение всего образца, ат.%|Замечания',
 [88,90,106,145,131,93,150,106,106,106,127,118,118,118,134,170,310],
 {A:int,H:'0.00',I:'0.00',J:'0.00',L:fmt,M:fmt,N:fmt,O:fmt,P:rho},1,'A1:K7',
 {center:'BCDFK',mark:[['Q','=LEN($Q2)>0']]});
await data('Координаты','PhasePositions','phase/coordinates',149,
 '№ PDF|Система|Формула|Доля 1|Доля 2|Доля 3|Фаза|Тип данных|Условия|Место в статье|Примечание|Совпадение в W13|DOI',
 [89,130,216,120,120,120,142,166,220,268,357,252,294],{A:int,D:pct,E:pct,F:pct},3,'A1:I6',{center:'BG',links:{M:DOI}});
await data('Ce по статьям','CeComparison','Ce_сверка',8,
 'Состав, ат.%|Код наблюдения|Источник №108|Tg №108, K|Tx №108, K|Tm №108, K|Tl №108, K|ΔTx №108, K|Dc №108, мм|ρ, г/см³|Vm, см³/моль|Интервал, мм|Источник №97|Tg №97, K|Tx №97, K|Tl №97, K|ΔTx №97, K|Dc №97, мм|ΔTg (97−108), K|ΔTx (97−108), K|ΔDc (97−108), мм',
 [160,203,210,109,109,109,109,122,110,120,125,127,260,108,108,108,118,110,132,132,142],
 {D:int,E:int,F:int,G:int,H:int,I:dm,J:rho,K:vol,N:int,O:int,P:int,Q:int,R:dm,S:int,T:int,U:dm},1,'A1:J9',
 {mark:[['U','=AND(COUNT(U2)>0,U2<>0)']]});
await data('Партии Ce','CeBatches','Ce_партии',11,
 'Партия|Номинал, ат.%|Ce, XRF, масс.%|O, XPS, масс.%|Статус Dc|Dc, мм|Кристаллы при Ø, мм|Место в статье',
 [104,182,135,135,178,104,160,308],{A:int,C:vol,D:vol,F:dm,G:dm},2,'A1:H12',
 {center:'BEH',mark:[['E','=$E2="нижняя граница"']]});
await data('Al–Fe–Gd','GdDiagnostic','Al_Fe_Gd_диагностика',48,
 'Узлов сетки|Метод|Состав, ат.%|Dc, мм|Оценка метода|Пар|C|Hit@2|Статус выборки',
 [126,107,181,108,149,103,108,112,226],
 {A:int,D:dm,E:'0.000000',F:int,G:fmt,H:hit},3,'A1:I7',{center:'BI'});
const registry=checks[0].vals;
assert.equal(registry.reduce((s,r)=>s+(r[8]?r[8].split(',').length:0),0),217);
assert.equal(new Set(registry.map(r=>r[0])).size,84);
assert.equal(new Set(checks[2].vals.map(r=>r[0])).size,39);
for (const row of checks[1].vals){
 assert(checks[2].vals.some(r=>r[0]===row[3]&&r[1]===row[0]&&r[2]===row[1]&&r[4]===row[2]),row[1]);
}
for (const r of checks[5].vals)for(const b of [5,9,13]){
 assert(Math.abs(r[b]*r[4]-r[b+2])<1e-6&&r[b+3]>=1&&r[b+3]<=r[3]);
}
for (const r of checks[6].vals)assert(r[7]-r[6]===r[8]&&r[4]!==r[5]);
const phases=checks[7].vals;
assert.equal(phases.filter(r=>r[10]==="λ'").length,5);
const b67=phases.filter(r=>r[0]===84&&['B6','B7'].includes(r[5]));
assert.equal(b67.length,4);
assert(b67.every(r=>r[15]==null&&r[16].includes('жидкость')));
wb.recalculate();
const out=await SpreadsheetFile.exportXlsx(wb);
await out.save(bookPath);
try{await fs.rename(bookPath+'.inspect.ndjson',path.join(here,'book.inspect.ndjson'))}catch(e){if(e.code!=='ENOENT')throw e}
const saved=await SpreadsheetFile.importXlsx(await FileBlob.load(bookPath));
let cells=0;
for(const [i,{name,addr,vals,headers,preview,tableName}]of checks.entries()){
 const sh=saved.worksheets.getItemAt(i);
 assert.equal(sh.name,name);
 const actual=sh.getRange(addr).values;
 assert.equal(actual.length,vals.length+1);
 assert.deepEqual(actual[0],headers);
 assert.equal(sh.tables.items.length,1);
 assert.equal(sh.tables.items[0].name,tableName);
 for(const [j,row]of vals.entries()){
  row.forEach((v,c)=>{
   let z=actual[j+1][c];
   assert(v===z||(v==null&&z==null)||(typeof v==='number'&&typeof z==='number'&&Math.abs(z-v)<=1e-14*Math.max(1,Math.abs(v))),[name,j,c,z,v].join('/'));
   cells++;
  });
 }
 const check=await saved.inspect({kind:'table',sheetId:name,range:'A1:E3',include:'values,formulas',tableMaxRows:3,tableMaxCols:5,maxChars:340});
 console.log(name,vals.length,check.ndjson.slice(0,170));
 const img=await wb.render({sheetName:name,range:preview,scale:1,format:'png'});
 await fs.writeFile(path.join(here,'view'+i+'.png'),new Uint8Array(await img.arrayBuffer()));
}
for(const [name,a,expr,v] of links){
 const rg=saved.worksheets.getItem(name).getRange(a);
 assert.equal(rg.formulas[0][0],expr);
 assert.equal(rg.values[0][0],v)
}
const scan=await saved.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:8},maxChars:450});
console.log(scan.ndjson);
console.log('Saved data and hyperlinks checked',cells,links.length,bookPath);
