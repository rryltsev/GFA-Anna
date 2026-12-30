import os,hashlib,csv,re,sys
from pathlib import Path
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_TAB_ALIGNMENT,WD_PARAGRAPH_ALIGNMENT as AJ
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT
from docx.shared import Pt,Cm,Twips,RGBColor
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from datetime import datetime
from copy import deepcopy
from lxml import etree as ET
import zipfile
here=Path(__file__).parent.resolve()
base=Path(os.environ['D'])
thesis=Path(os.environ['SOURCE'])
assert hashlib.sha256(thesis.read_bytes()).hexdigest()=='cf2d1f68eb4485a4a1db59ee485d04d13f6286cb38f1d9993ffd32fd04fdac6d'
hashes={k:v for v,k in [l.split('  ') for l in (base/'RESULTS_SHA256.txt').read_text(encoding='utf8').splitlines()]}
def read(name):
 assert hashlib.sha256((base/name).read_bytes()).hexdigest()==hashes[name]
 with (base/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
pred={(p['system'],p['model']):p for p in read('predictions.csv') if p['run']=='base'}
dist={p['model']:p for p in read('location_summary.csv') if p['run']=='base'}
data={(p['system'],p['model'],int(p['k'])):p for p in read('metrics.csv') if p['task']=='B' and p['run']=='base' and p['rule']=='direct'}
doc=Document(here/'template4.docx')
sec=doc.sections[0];width=sec.page_width-sec.left_margin-sec.right_margin
doc.core_properties.author=''
doc.core_properties.title='2.3.3. Сопоставление расчетных и экспериментальных данных по стеклообразующей способности трехкомпонентных сплавов'
doc.core_properties.subject='Глава 2. Результаты исследований'
doc.core_properties.comments=''
doc.core_properties.last_modified_by=''
doc.core_properties.created=doc.core_properties.modified=datetime(2026,12,24)
for p in sec.header.paragraphs:
 for r in p.runs:
  if r.text=='20':r.text='1'
def elem(t,**attrs):
 node=OxmlElement(t)
 for k,v in attrs.items():node.set(qn(t.split(':')[0]+':'+k),str(v))
 return node
def styled(p,t,sz=12,b=False,i=False,sub=False,sup=False,font='Times New Roman'):
 r=p.add_run(t)
 r.font.name=font;r.font.size=Pt(sz)
 if sub:r.font.subscript=True
 if sup:r.font.superscript=True
 if b:r.bold=True
 if i:r.italic=True
 return r
def rich(p,s,sz=12,b=False):
 s=re.sub(r'(?<=\d) (ат\. %|мм|К/с|кДж/моль|%|К\b)',lambda x:'\u00a0'+x[1].replace(' ','\u00a0'),s)
 s=re.sub(r'(?<=\d) (?=\d{3}\b)','\u00a0',s)
 s=re.sub(r'(?<!\w)([ВвКкСсУуИиОоАаНн]|на|из|по|от|до|для|при|рис\.|табл\.|см\.|п\.|ур\.) ',r'\1'+'\u00a0',s)
 s=re.sub(r'(?<=[A-Za-z])(?<![a-z][a-z])(\d+(?:,\d+)?)(?=[A-Z]|\b)',lambda x:'_{'+x[1]+'}',s) if False else s
 s=re.sub(r'((?:Zr|Al|Gd|Mg|Ni|Cu|Co))(\d+(?:,\d+)?)',r'\1_{\2}',s)
 toks=re.split(r'(_\{[^}]+\}|\^\{[^}]+\}|~[^~]+~)',s)
 for tok in toks:
  if not tok:continue
  if tok.startswith('_{'):styled(p,tok[2:-1],sz,b,sub=True)
  elif tok.startswith('^{'):styled(p,tok[2:-1],sz,b,sup=True)
  elif tok[0]=='~':styled(p,tok[1:-1],sz,b,i=True)
  else:styled(p,tok,sz,b)
 return p
def para(text='',indent=425,align=AJ.JUSTIFY,keep=False,sz=12,b=False,line=1.5,bef=0,aft=0,together=False):
 p=doc.add_paragraph()
 f=p.paragraph_format
 p.alignment=align
 f.first_line_indent=Twips(indent)
 f.line_spacing=line
 f.space_before=Pt(bef);f.space_after=Pt(aft)
 f.widow_control=True;f.keep_with_next=keep;f.keep_together=together
 return rich(p,text,sz,b)
def cap(s,above=True):
 return para(s,0,AJ.CENTER,above,12,False,1.5,6 if above else 0,3 if above else 6,True)
def figure(name,title):
 p=para('',0,AJ.CENTER,True,line=1,bef=5)
 img=p.add_run().add_picture(str(here/(name+'.png')),width=Twips(9500))
 img._inline.docPr.set('descr',re.sub('[~_{}]','',title))
 cap(title,False)
def number(x,ds=2,strip=True):
 s=f'{float(x):.{ds}f}'
 return (s.rstrip('0').rstrip('.') if strip and ds else s).replace('.',',')
def formula(s,model):
 x=pred[s,model]
 return 'Zr'+x['grid_a']+s+x['grid_b']+'Al'+x['grid_c']
def table(rows,widths,size=10.5,merges=(),headers=1,left=(0,),padding=27):
 assert abs(sum(widths)-1)<.001 and all(len(r)==len(widths) for r in rows)
 t=doc.add_table(rows=len(rows),cols=len(widths))
 t.style='Table Grid';t.autofit=False;t.alignment=WD_TABLE_ALIGNMENT.CENTER
 w=9470
 for col,wi in zip(t.columns,widths):col.width=Twips(round(w*wi))
 mar=elem('w:tblCellMar')
 for tag,val in [('top',padding),('left',55),('bottom',padding),('right',55)]:mar.append(elem('w:'+tag,w=val,type='dxa'))
 t._tbl.tblPr.append(mar)
 for row in t.rows:
  for cell,v in zip(row.cells,widths):cell.width=Twips(round(v*w))
 for y,x,ye,xe in merges:t.cell(y,x).merge(t.cell(ye,xe))
 for k,row in enumerate(rows):
  tr=t.rows[k]._tr.get_or_add_trPr()
  tr.append(elem('w:cantSplit'))
  if k<headers:tr.append(elem('w:tblHeader'))
  for j,txt in enumerate(row):
   if txt is None:continue
   cell=t.cell(k,j)
   cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
   p=cell.paragraphs[0]
   p.alignment=AJ.LEFT if j in left and k>=headers else AJ.CENTER
   f=p.paragraph_format
   f.space_after=f.space_before=Pt(0);f.line_spacing=1.12;f.first_line_indent=Pt(0)
   f.keep_together=True;f.keep_with_next=k<headers
   rich(p,txt,size)
 return t
def mrun(s,plain=False):
 n=elem('m:r')
 pr=elem('m:rPr')
 pr.append(elem('m:sty',val='p' if plain else 'i'));n.append(pr)
 wr=elem('w:rPr');wr.append(elem('w:rFonts',ascii='Cambria Math',hAnsi='Cambria Math'));wr.append(elem('w:sz',val=24));n.append(wr)
 t=elem('m:t');t.text=s;n.append(t)
 return n
def node(tag,*things):
 t=elem('m:'+tag)
 for x in things:
  if isinstance(x,str):x=mrun(x)
  t.append(x)
 return t
def sub(a,b,plain=False):
 return node('sSub',node('e',a),node('sub',mrun(b,plain)))
def frac(a,b):return node('f',node('num',a),node('den',b))
def summation(low,up,*items):
 w=node('naryPr',elem('m:chr',val='∑'),elem('m:limLoc',val='undOvr'))
 if not up:w.append(elem('m:supHide',val='1'))
 return node('nary',w,node('sub',low),node('sup',up),node('e',*items))
def equation(no,*items):
 p=para('',0,AJ.LEFT,True,line=1.12,bef=5,aft=5,together=True)
 f=p.paragraph_format.tab_stops
 f.add_tab_stop(Twips(4835),WD_TAB_ALIGNMENT.CENTER)
 f.add_tab_stop(Twips(9635),WD_TAB_ALIGNMENT.RIGHT)
 p.add_run('\t')
 p._p.append(node('oMath',*items))
 p.add_run('\t(2.3.'+str(no)+')')
def heading(t):
 return para(t,0,AJ.JUSTIFY,True,b=True,aft=6,together=True)
def source(n,text,doi):
 p=para('['+str(n)+'] '+text+' ',0,AJ.JUSTIFY,False,12,line=1.5,aft=6,together=True)
 h=elem('w:hyperlink')
 h.set(qn('r:id'),p.part.relate_to('https://doi.org/'+doi,RT.HYPERLINK,is_external=True))
 r=styled(p,'DOI '+doi+'.',12)
 h.append(r._r);p._p.append(h)
heading('2.3.3. СОПОСТАВЛЕНИЕ РАСЧЕТНЫХ И ЭКСПЕРИМЕНТАЛЬНЫХ ДАННЫХ ПО СТЕКЛООБРАЗУЮЩЕЙ СПОСОБНОСТИ ТРЕХКОМПОНЕНТНЫХ СПЛАВОВ')
para('Как было показано выше (см. п. 2.3.1.2), область составов с наибольшей стеклообразующей способностью (Best GFA) в системах Zr–Ni–Al и Zr–Co–Al расположена вблизи точки пересечения локальных минимумов функций Θ, обозначенной нами 1А, а в системе Zr–Cu–Al – вблизи точки 2А (рис. 2.3.5, 2.3.7). В указанных точках параметр ~P~_{HSS} имеет второе по величине из наиболее отрицательных значений, рассчитанных для шести точек пересечения [279].')
para('В связи с этим представляет интерес установить, насколько изменится критический диаметр ~D~_{max} объемно-аморфного сплава при переходе от предсказанного нами состава к близлежащим составам. С этой целью нами сопоставлены расчетные составы со значениями ~D~_{max} экспериментально полученных сплавов. Для каждой системы рассматривали сплавы, полученные в одной работе в одинаковых условиях.')
para('Для системы Zr–Ni–Al использованы данные Y.H. Li и др. [290] для 36 сплавов, полученных литьем в медную форму (табл. 2.3.1). Для системы Zr–Co–Al из приведенных в табл. 2.3.2 данных выбраны результаты работы K.M. Yu и др. [306] для 8 сплавов с постоянным содержанием алюминия, равным 16 ат. %. В данной работе стержни получали всасыванием расплава в водоохлаждаемую медную форму.')
para('В системе Zr–Cu–Al B.W. Zhou и др. [351] получили стеклообразный стержень наибольшего диаметра (18 мм) для сплава Zr50Cu42Al8. Ввиду отсутствия полных данных по ~D~_{max} для остальных исследованных в [351] сплавов с содержанием 8 ат. % Al расчетные составы сопоставляли только с составом Zr50Cu42Al8.')
para('Отклонение ~d~ расчетного состава от состава сплава с наибольшим в данной серии значением ~D~_{max} определяли по уравнению',keep=True)
equation(40,'d','=',frac('1','2'),summation('i=1','3','|',sub('c','i'),'−',node('sSubSup',node('e','c'),node('sub','i'),node('sup','*')),'|'),',')
para('где ~c~_{i} и ~c~_{i}^{*} – содержание ~i~-го компонента в расчетном и экспериментально полученном сплавах соответственно, ат. %. При наличии двух сплавов с одинаковым наибольшим значением ~D~_{max} за ~d~ принимали меньшее из двух значений. Для трехкомпонентной системы величина ~d~ численно равна наибольшему из абсолютных отклонений по содержанию отдельных компонентов.',0)
para('В табл. 2.3.15 представлены составы, соответствующие первому (I) и второму (II) из наиболее отрицательных значений ~P~_{HSS} в точках пересечения. Нумерация точек соответствует принятой в табл. 2.3.3.',keep=True)
cap('Таблица 2.3.15 – Составы сплавов систем Zr–Ni(Co, Cu)–Al в точках пересечения локальных минимумов функций Θ и величины ~d~ при использовании моделей Gallego и Toop для расчета Δ~H~_{mix}')
t=[['Система','Модель','I',None,None,'II',None,None],[None,None,'Точка','Состав сплава','~d~, ат. %','Точка','Состав сплава','~d~, ат. %']]
for s in ['Ni','Co','Cu']:
 for mod in ['Gallego','Toop']:
  r=['Zr–'+s+'–Al' if mod=='Gallego' else None,mod]
  for num in ['1','2']:
   m=mod+num
   r.extend([pred[s,m]['family'],formula(s,m),dist[m][s]])
  t.append(r)
table(t,[.132,.108,.09,.194,.096,.09,.194,.096],merges=[(0,0,1,0),(0,1,1,1),(0,2,0,4),(0,5,0,7),(2,0,3,0),(4,0,5,0),(6,0,7,0)],headers=2,left=())

para('Из табл. 2.3.15 видно, что при использовании модели Gallego переход от точки 2А к точке 1А для систем Zr–Ni–Al и Zr–Co–Al приводит к уменьшению ~d~ с 25 до 3 и с 23 до 0 ат. % соответственно. Для системы Zr–Cu–Al наблюдается обратная последовательность расположения указанных точек. В данном случае меньшая величина ~d~ (9 ат. %) соответствует точке 2А. При использовании модели Toop характер изменения ~d~ сохраняется.',bef=6)
para('Отметим, что для одного и того же состава Zr56Co28Al16 в работах [303] и [306] приведены существенно различающиеся значения ~D~_{max}, равные 18 и 7 мм соответственно. В работе [306] стержень диаметром 7 мм получен также для предсказанного нами состава Zr55Co29Al16. Поэтому при сопоставлении с данными [306] величина ~d~ для модели Gallego равна нулю, а с данными T. Wada и др. [303] – 1 ат. %. Для модели Toop соответствующие значения ~d~ равны 3 и 4 ат. %.')
para('В каждой из трех систем из шести точек пересечения наиболее близкой по составу к экспериментально полученному сплаву с наибольшим ~D~_{max} оказалась точка II. Для выяснения того, в какой мере данный результат связан с выбором точки пересечения, нами рассмотрены все 6³ = 216 возможных сочетаний по одной точке для каждой из трех систем. Только при выборе точки II во всех трех системах среднее значение ~d~ оказалось наименьшим и составило 4,00 и 5,33 ат. % для моделей Gallego и Toop соответственно. При усреднении по всем сочетаниям получены значения 28,22 и 27,39 ат. %.')
para('Полученные значения ~d~ характеризуют отклонение предсказанного состава от состава с наибольшим известным ~D~_{max}. По величине этого отклонения нельзя судить о ширине области аморфизации. Так, данные работы [306] относятся лишь к одному сечению концентрационного треугольника.')
para('Для выяснения роли геометрического фактора Γ нами дополнительно рассчитаны параметры ~P~_{HSS} и Θ с использованием одних и тех же атомных радиусов и энтальпий смешения. Энтальпию смешения трехкомпонентного расплава ~H~_{0} определяли по уравнению',keep=True)
equation(41,sub('H','0'),'=','4',summation('i<j','',sub('x','i'),sub('x','j'),sub('h','ij')),',')
para('где ~x~_{i}, ~x~_{j} – атомные доли компонентов, ~h~_{ij} – энтальпия смешения жидкого эквиатомного сплава соответствующей двухкомпонентной системы, кДж/моль. При расчете параметров ~P~_{HS} и ~P~_{HSS} (см. ур. 2.1.5, 2.1.7) [314, 315, 403] значение Δ~H~_{mix} принимали равным ~H~_{0}. Энтропию размерного несоответствия определяли в рамках модели твердых сфер [45] при плотности упаковки ξ = 0,64.',0)
para('Для каждой пары функций ~P~_{HSS}Γ и ~P~_{HSS}/Γ найдены две точки пересечения локальных минимумов (см. ур. 2.3.11–2.3.13). При увеличении числа начальных значений концентрации по каждой оси с 10 до 20 положение и порядок следования шести точек сохранились. Этот вариант расчета обозначен Θ(~H~_{0}).')
para('Атомные радиусы и величины ~h~_{ij} взяты из работы M. Gabski и др. [404]. По методике [404] рассчитана также критическая скорость охлаждения ~R~_{c}. Минимумы ~H~_{0}, ~P~_{HS}, ~P~_{HSS} и ~R~_{c} определяли во всем концентрационном треугольнике с шагом 1 ат. % (4851 состав для каждой системы).')
para('На рис. 2.3.34 представлено положение минимумов параметра ~P~_{HSS} и точек пересечения локальных минимумов функций Θ относительно составов экспериментально полученных объемно-аморфных сплавов.',keep=True)
figure('ternary','Рисунок 2.3.34 – Расположение расчетных и экспериментально исследованных составов в системах Zr–Ni–Al (а) [290], Zr–Co–Al (б) [306] и Zr–Cu–Al (в) [351]. I и II – обозначения, принятые в табл. 2.3.15. Содержание компонентов приведено в ат. %')
para('Из рис. 2.3.34 видно, что для систем Zr–Ni–Al и Zr–Co–Al минимум параметра ~P~_{HSS} смещен относительно составов сплавов с наибольшими значениями ~D~_{max} в сторону меньшего содержания циркония. Так, для системы Zr–Ni–Al минимуму ~P~_{HSS} соответствует состав Zr38Ni43Al19, а точке пересечения II – Zr53Ni29Al18. При этом содержание циркония в сплавах с ~D~_{max} = 15 мм составляет 58 и 60 ат. % [290]. Для системы Zr–Cu–Al характерно завышенное содержание алюминия в составе, отвечающем минимуму ~P~_{HSS} (26 ат. % по сравнению с 8 ат. % в сплаве Zr50Cu42Al8).')
para('Аналогичные расчеты выполнены с использованием значений ~h~_{ij}, приведенных в работе A. Takeuchi и A. Inoue [405] (табл. 2.3.16).')
para('Для сравнения нами рассчитаны также значения ~D~_{max} методом случайного леса (RF) [406]. Из 998 записей базы Materials Data Facility [407] исключены данные по рассматриваемым тройным системам и работам, использованным для сопоставления, сводная выборка и данные для клиновидных образцов. Для повторяющихся составов приняты медианные значения ~D~_{max}. Для обучения использованы атомные доли элементов и критические диаметры 825 сплавов, полученных в различных условиях. Выбирали состав с наибольшим расчетным значением ~D~_{max}.')
cap('Таблица 2.3.16 – Отклонения расчетных составов от составов объемно-аморфных сплавов с наибольшими значениями ~D~_{max} в системах Zr–Ni–Al, Zr–Co–Al и Zr–Cu–Al')
sensitivity={x['model']:x for x in read('location_summary.csv') if x['run']=='takeuchi'}
t=[['Способ определения состава','~d~, ат. %',None,None,'Среднее значение ~d~, ат. %'],[None,'Zr–Ni–Al','Zr–Co–Al','Zr–Cu–Al',None]]
for m,label in [('Gallego2','Θ, II, модель Gallego [279]'),('Toop2','Θ, II, модель Toop [279]'),('H','Минимум ~H~_{0} [404]'),('P_HS','Минимум ~P~_{HS} [404]'),('P_HSS','Минимум ~P~_{HSS} [404]'),('Theta1','Θ(~H~_{0}), I [404]'),('Theta2','Θ(~H~_{0}), II [404]'),('altP_HSS','Минимум ~P~_{HSS} [405]'),('altTheta2','Θ(~H~_{0}), II [405]'),('Rc','Минимум ~R~_{c} [404]'),('RF','Метод случайного леса [406, 407]'),('Random','Равновероятный выбор состава')]:
 d=sensitivity[m[3:]] if m.startswith('alt') else dist[m]
 t.append([label]+[number(d[k]) for k in ['Ni','Co','Cu']]+[number(d['mean_d'],2,False)])
table(t,[.393,.14,.14,.14,.187],merges=[(0,0,1,0),(0,1,0,3),(0,4,1,4)],headers=2)
para('Примечание. Для параметров ~H~_{0}, ~P~_{HS}, ~P~_{HSS} и Θ(~H~_{0}) ссылки [404, 405] указывают источник значений ~h~_{ij}. Составы точек пересечения приведены к ближайшему узлу концентрационной сетки. При равновероятном выборе усреднение проводили по всем узлам сетки.',0,sz=10.5,line=1.15,bef=4,aft=4)
para('Как видно из табл. 2.3.16, при использовании одних и тех же величин ~h~_{ij} [404] учет геометрического фактора Γ и выбор точки II приводят к уменьшению ~d~ для систем Zr–Ni–Al, Zr–Co–Al и Zr–Cu–Al на 15, 14 и 11 ат. % соответственно. Средняя величина ~d~ уменьшается с 18,33 до 5,00 ат. %. Если же из шести точек пересечения выбрать точку с наиболее отрицательным значением ~P~_{HSS} (I), то величина ~d~ в среднем возрастает до 20,33 ат. %.')
para('При уменьшении шага по концентрации с 1 до 0,5 ат. % разность средних значений ~d~ для минимума ~P~_{HSS} и точки II сохранилась равной 13,33 ат. %. При использовании значений ~h~_{ij} по данным [405] эта разность составила 11,33 ат. %. Во всех трех системах величина ~d~ для точки II, найденной по модели Gallego, меньше, чем для минимума ~R~_{c} и состава, рассчитанного методом RF.')


para('На рис. 2.3.35 представлены концентрационные зависимости ~D~_{max} для двух сечений концентрационных треугольников, проходящих через точки 1А, найденные с использованием модели Gallego (см. табл. 2.3.15).',keep=True)
figure('cuts','Рисунок 2.3.35 – Зависимость критического диаметра ~D~_{max} от содержания циркония в сплавах систем Zr–Ni–Al при 15 ат. % Al (а) [290] и Zr–Co–Al при 16 ат. % Al (б) [306]. Звездами отмечены предсказанные нами составы, стрелками – значения ~D~_{max} менее 5 мм')
para('Для сплава Zr55Ni30Al15 значение ~D~_{max} равно 5 мм. Замена 3 ат. % Ni на Zr при постоянном содержании алюминия приводит к увеличению ~D~_{max} в три раза. При дальнейшем увеличении содержания циркония до 60 ат. % величина ~D~_{max} остается равной 15 мм, а затем уменьшается (рис. 2.3.35, а). В системе Zr–Co–Al (рис. 2.3.35, б) для предсказанного состава Zr55Co29Al16 и близлежащего состава Zr56Co28Al16 получены стержни одинакового диаметра 7 мм, наибольшего для данной серии.')
para('В связи с этим нами дополнительно рассмотрена возможность выбора одного и трех составов из числа экспериментально исследованных в работах [290, 306]. При выборе составов сведения о ~D~_{max} не использовались. В случае параметров Θ выбирали составы, ближайшие к расчетной точке пересечения согласно ур. (2.3.40), без предварительного округления ее координат. В остальных случаях выбирали составы с наименьшими значениями соответствующего параметра или с наибольшим рассчитанным методом RF значением ~D~_{max}.')
para('За ~D~(~k~) принимали наибольшее из экспериментальных значений критического диаметра для ~k~ выбранных составов. Разность между наибольшим значением критического диаметра во всей исследованной серии ~D~^{*} и величиной ~D~(~k~) определяли по уравнению',keep=True)
equation(42,'ΔD','(','k',')','=',node('sSup',node('e','D'),node('sup','*')),'−','D','(','k',')',',     ','k','=','1',', ','3','.')
para('В случае одинаковых расчетных значений параметра или одинакового удаления нескольких составов от точки пересечения учитывали все равновероятные варианты выбора и усредняли полученные значения ~D~(~k~). Для сравнения определяли также состав, для которого сумма расстояний до остальных экспериментально исследованных составов данной серии минимальна (медоид).',bef=2)
cap('Таблица 2.3.17 – Наибольшие экспериментальные значения критического диаметра ~D~(~k~) при выборе одного и трех составов из числа исследованных в работах [290, 306]')
t=[['Способ выбора состава','Zr–Ni–Al [290]',None,'Zr–Co–Al [306]',None],[None,'~D~(1), мм','~D~(3), мм','~D~(1), мм','~D~(3), мм']]
for model,lab in [('Gallego2','Θ, II, модель Gallego'),('Toop2','Θ, II, модель Toop'),('Theta1','Θ(~H~_{0}), I'),('Theta2','Θ(~H~_{0}), II'),('P_HSS','Минимум ~P~_{HSS}'),('P_HS','Минимум ~P~_{HS}'),('H','Минимум ~H~_{0}'),('Rc','Минимум ~R~_{c}'),('RF','Метод случайного леса'),('Medoid','Медоид и ближайшие к нему составы'),('Random','Случайный выбор')]:
 row=[lab]
 for s in ('Ni','Co'):
  for k in (1,3):
   r=data[s,model,k]
   if r['censored']=='True':val='< 5' if model!='Random' else ('от 7,22 до 8,61' if k==1 else 'от 11,38 до 11,46')
   else:val=number(r['D_lower'],3 if model=='Random' and s=='Co' and k==1 else 2)
   row.append(val)
 t.append(row)
table(t,[.373,.165,.182,.14,.14],merges=[(0,0,1,0),(0,1,0,2),(0,3,0,4)],headers=2)
para('Примечание. Для десяти составов системы Zr–Ni–Al в табл. 2.3.1 указано ~D~_{max} < 5 мм. Для этих составов принимали 0 ≤ ~D~_{max} < 5 мм. В последней строке границы интервалов округлены. При совпадении оценок приведены средние значения по всем вариантам выбора.',0,sz=10.5,line=1.15,bef=4,aft=4)
para('Из табл. 2.3.17 видно, что при выборе одного состава по положению точки II, рассчитанной с использованием модели Gallego, в обеих системах получены большие значения ~D~(1), чем при выборе по минимуму ~P~_{HSS}, минимуму ~R~_{c} и методом RF. Однако для системы Zr–Ni–Al при выборе трех ближайших к точке 1А составов Zr55Ni30Al15, Zr57Ni30Al13 и Zr53Ni30Al17 наибольший диаметр составляет всего 6 мм. В случае Θ(~H~_{0}) в число трех выбранных составов входит сплав Zr56Ni27Al17, для которого ~D~_{max} = 12 мм.')
para('Отметим, что для системы Zr–Ni–Al точке II в расчете Θ(~H~_{0}) ближе всего состав Zr53Ni30Al17, а минимуму ~P~_{HSS} среди исследованных составов отвечает Zr52Ni33Al15. Для обоих сплавов в работе [290] приведено ~D~_{max} < 5 мм. Установить, для какого из них значение ~D~_{max} больше, по этим данным невозможно. Для системы Zr–Co–Al к расчетной точке II одинаково близки составы Zr54Co30Al16 и Zr55Co29Al16 с ~D~_{max}, равными 6 и 7 мм. Среднее значение ~D~(1) составляет 6,5 мм, а при выборе по минимуму ~P~_{HSS} – 2 мм.')
para('Таким образом, при равном весе обеих систем разность средних значений Δ~D~(1), полученных для точки II в расчете Θ(~H~_{0}) и для минимума ~P~_{HSS}, лежит в пределах от −4,75 до +0,25 мм, не включая границы интервала. Однозначно установить знак этой разности нельзя.')
para('При выборе трех составов по положению точки II в расчете Θ(~H~_{0}) величина Δ~D~(3) равна 3 мм для системы Zr–Ni–Al и нулю для системы Zr–Co–Al. При выборе по минимуму ~P~_{HSS} для первой системы 10 мм < Δ~D~(3) ≤ 15 мм, для второй Δ~D~(3) = 2 мм. Использование непосредственно значений ~P~_{HSS} из табл. 2.3.1 и 2.3.2 дает те же значения ~D~(1) и ~D~(3), что и при расчете с применением ур. (2.3.41).')
para('Представляет интерес, что в системе Zr–Ni–Al медоидом является сплав Zr60Ni25Al15 с ~D~_{max} = 15 мм. В системе Zr–Co–Al при выборе трех составов указанным способом в их число также входит сплав с наибольшим значением ~D~_{max}. Таким образом, результат выбора в значительной степени зависит от того, в какой части концентрационного треугольника и с каким шагом по концентрации были исследованы сплавы.')
para('Для выяснения влияния способа отбора все исследованные составы располагали также в порядке увеличения расстояния от предсказанного состава. В этом случае для метода RF значения ~D~(1) в системах Zr–Ni–Al и Zr–Co–Al составили 8 и 3,5 мм соответственно. При таком способе выбора в системе Zr–Ni–Al для RF получено большее значение ~D~(1), чем для модели Gallego.')
para('Поскольку данные по системам Zr–Ni–Al, Zr–Co–Al и Zr–Cu–Al использованы нами при разработке термодинамическо-геометрической модели [279], аналогичный расчет проведен для системы Mg–Cu–Gd. В работе J.-L. Soubeyroux и др. [408] аморфные сплавы получены литьем в медную форму конической конфигурации. Поэтому данные для 11 сплавов данной системы [407, 408] рассмотрены отдельно.')
para('Наибольшее значение ~D~_{max} = 9 мм получено для сплава Mg62,5Cu26,5Gd11. Точке II в расчете Θ(~H~_{0}) соответствует состав Mg11,13Cu34,10Gd54,77, значительно отличающийся от экспериментального. При приведении расчетного состава к ближайшему узлу сетки величина ~d~ составляет 51,5 ат. %, а для минимума ~P~_{HSS} – 54,5 ат. %. Несмотря на столь большое расхождение, в обоих случаях из числа 11 исследованных сплавов первым выбирается сплав Mg58,5Cu30,5Gd11 с ~D~_{max} = 8 мм. При выборе трех составов величина ~D~(3) остается равной 8 мм.')
para('Методом RF для системы Mg–Cu–Gd получено ~d~ = 8 ат. %. Сплав Mg62,5Cu26,5Gd11 оказался третьим в ряду убывания рассчитанных значений ~D~_{max}. При дополнительном исключении из обучающей выборки многокомпонентных сплавов, содержащих любую из четырех исследованных троек элементов, число составов уменьшилось с 825 до 686. В этом случае сплав Mg62,5Cu26,5Gd11 занял восьмое место и значение ~D~(3) уменьшилось с 9 до 8 мм.')
para('На рис. 2.3.36 сопоставлены величины Δ~D~(~k~) для трех систем. Числа в скобках у обозначения RF соответствуют числу составов, использованных для обучения.',keep=True)
figure('loss','Рисунок 2.3.36 – Разность Δ~D~(~k~) между наибольшим критическим диаметром в исследованной серии и наибольшим диаметром для одного и трех выбранных составов в системах Zr–Ni–Al (а), Zr–Co–Al (б) и Mg–Cu–Gd (в). На рис. 2.3.36, а незакрашенные символы обозначают нижнюю границу, не входящую в интервал')
para('Таким образом, для систем Zr–Ni–Al, Zr–Co–Al и Zr–Cu–Al показано, что при одном и том же способе расчета энтальпии смешения выбор точки пересечения локальных минимумов функций Θ со вторым по величине из наиболее отрицательных значений ~P~_{HSS} позволяет существенно уточнить положение области Best GFA. Выбор точки с наиболее отрицательным значением ~P~_{HSS} к такому результату не приводит.',bef=4)
para('При выборе трех составов из числа исследованных сплавов систем Zr–Ni–Al и Zr–Co–Al учет геометрического фактора Γ и выбор точки II позволили выбрать сплавы с большими значениями ~D~_{max}, чем при использовании только параметра ~P~_{HSS}. Для одной плавки такое преимущество установлено лишь для системы Zr–Co–Al. Результаты, полученные для системы Mg–Cu–Gd, свидетельствуют о необходимости дополнительной проверки указанной закономерности для систем с другим соотношением атомных радиусов и энтальпий смешения компонентов.')
p=para('ДОПОЛНЕНИЕ К СПИСКУ ЛИТЕРАТУРЫ',0,AJ.CENTER,True,b=True,aft=12)
p.paragraph_format.page_break_before=True
source(403,'Vincent S., Murty B.S., Bhatt J. Prediction of bulk metallic glass formation in Cu–Zr–Ag–Hf system by thermodynamic and topological modeling // Transactions of the Indian Institute of Metals. — 2012. — Vol. 65. — No. 6. — P. 827–831.','10.1007/s12666-012-0209-7')
source(404,'Gabski M., Peterlechner M., Wilde G. Exploring the phase space of multi-principal-element alloys and predicting the formation of bulk metallic glasses // Entropy. — 2020. — Vol. 22. — No. 3. — Art. 292.','10.3390/e22030292')
source(405,'Takeuchi A., Inoue A. Classification of bulk metallic glasses by atomic size difference, heat of mixing and period of constituent elements and its application to characterization of the main alloying element // Materials Transactions. — 2005. — Vol. 46. — No. 12. — P. 2817–2829.','10.2320/matertrans.46.2817')
source(406,'Zhao J., Liang Y., Wei G., He J., Zeng J., He S., Wu C. A method based on property primitives and transformer for predicting the critical casting diameter of bulk metallic glasses // Physica Scripta. — 2026. — Vol. 101. — Art. 296009.','10.1088/1402-4896/ae8ac8')
source(407,'Voyles P.M., Schultz L.E., Morgan D., Francis C., Afflerbach B., Hakeem A. Metallic Glasses and their Properties [Набор данных] // Materials Data Facility. — 2021.','10.18126/fs5e-kr15')
source(408,'Soubeyroux J.-L., Puech S., Blandin J.-J. Synthesis of new Mg-based bulk metallic glasses with high glass forming ability // Materials Science and Engineering A. — 2007. — Vol. 449–451. — P. 253–256.','10.1016/j.msea.2006.02.429')
f=here/'section.docx'
doc.save(f)
print(f,len(doc.paragraphs),len(doc.tables),len(doc.inline_shapes))

