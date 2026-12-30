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
assert hashlib.sha256((here/'template4.docx').read_bytes()).hexdigest()=='85c5679f54fa8481e7dd10df69ca59617b34241c54029f52c2eb43f49d9b1d93'
doc=Document(here/'template4.docx')
sec=doc.sections[0];width=sec.page_width-sec.left_margin-sec.right_margin
doc.core_properties.author=''
doc.core_properties.title='2.3.4. Сравнение методов прогнозирования стеклообразующей способности тройных сплавов'
doc.core_properties.subject='Глава 2. Результаты исследований'
doc.core_properties.comments=''
doc.core_properties.last_modified_by=''
doc.core_properties.created=doc.core_properties.modified=datetime(2026,12,30)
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
 s=re.sub(r'((?:Zr|Al|Gd|Mg|Ni|Cu|Co|Ho|Ce|Ga|Yb|Pd|Zn|La|Ag))(\d+(?:,\d+)?)',r'\1_{\2}',s)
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
def figure(name,title,wi=9400):
 p=para('',0,AJ.CENTER,True,line=1,bef=5)
 img=p.add_run().add_picture(str(here/(name+'.png')),width=Twips(wi))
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
 if isinstance(up,str) and not up:w.append(elem('m:supHide',val='1'))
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
 return para(t,0,AJ.LEFT,True,b=True,aft=6,together=True)
def source(n,text,doi):
 p=para('['+str(n)+'] '+text+' ',0,AJ.JUSTIFY,False,12,line=1.5,aft=6,together=True)
 h=elem('w:hyperlink')
 h.set(qn('r:id'),p.part.relate_to('https://doi.org/'+doi,RT.HYPERLINK,is_external=True))
 r=styled(p,'DOI '+doi+'.',12)
 h.append(r._r);p._p.append(h)
