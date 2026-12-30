import csv,re,zipfile
from pathlib import Path
from docx import Document
from docx.shared import Pt, Inches,RGBColor
from docx.oxml import OxmlElement as E
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from urllib.parse import unquote
p=Path('GFA_Benchmark/literature_request/Очередь_09.csv')
rows=list(csv.DictReader(p.open(encoding='utf-8-sig'),delimiter=';'))
md=p.with_suffix('.md').read_text(encoding='utf8')
d=Document()
sec=d.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.left_margin=sec.right_margin=sec.top_margin=sec.bottom_margin=Inches(1)
for name,size in [('Normal',12),('Heading 1',15),('Title',18),('Footer',10)]:
 st=d.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size);st.font.color.rgb=RGBColor.from_string('000000')
 for z in st.element.xpath('./w:rPr/w:rFonts'):
  for k in list(z.attrib):
   if 'theme'in k.lower():del z.attrib[k]
 for z in st.element.xpath('./w:pPr/w:pBdr'):z.getparent().remove(z)
 st.paragraph_format.space_after=Pt(6);st.paragraph_format.line_spacing=1.1
 if name in ('Heading 1','Title'):st.font.bold=True;st.paragraph_format.space_before=Pt(12)
def link(a,t,u):
 if not u.startswith('http'):a.add_run(t);return
 h=E('w:hyperlink');h.set(qn('r:id'),d.part.relate_to(u,RT.HYPERLINK,is_external=True))
 r=a.add_run(t);r.font.color.rgb=RGBColor.from_string('075889');r.underline=True;h.append(r._r);a._p.append(h)
def para():
 a=d.add_paragraph();a.paragraph_format.keep_together=True;return a
f=sec.footer.paragraphs[0];f.alignment=1;f.add_run('Dmax и H15     /     29.12.2026      —      ')
z=E('w:fldSimple');z.set(qn('w:instr'),'PAGE');f._p.append(z)
d.add_heading('Статьи для скачивания по Dmax и H15',0)
d.add_paragraph('В списке 86 работ, из них 57 добавлены в девятом поиске. Сохранены номера из общей очереди. Ссылка DOI открывает страницу публикации.')
a=para();a.add_run('Для поиска новых систем ').bold=True;a.add_run('сначала нужны № 47 и 09, затем № 48 и 07. Работа № 108 поможет проверить Ce–Cu–Ga. № 104, 61, 21 и 105 нужны для фазовых сечений и структур.')
prev=None
for x in rows:
 if prev!=x['Приоритет']:
  prev=x['Приоритет'];d.add_heading(prev+' ('+str(sum(y['Приоритет']==prev for y in rows))+')',1)
 a=para();a.paragraph_format.keep_with_next=True;a.paragraph_format.space_before=Pt(6);a.paragraph_format.space_after=Pt(2)
 a.add_run('№ '+x['№'].zfill(2)+'    '+x['Система']+'    '+x['Ветка']).bold=True
 if x['Добавлена']=='да':a.add_run('    Новая').italic=True
 a.add_run('\n'+x['Статья'].strip()+'\n');link(a,x['DOI'],x['Ссылка'])
 a=para();r=a.add_run(x['Что проверить']);r.font.size=Pt(11);r.font.color.rgb=RGBColor.from_string('303F4C')
def rich(t):
 a=para()
 for v in re.split(r'(\[[^\]]+\]\([^)]+\)|\*\*[^*]+\*\*|\*[^*]+\*)',t):
  if v.startswith('[')and ']('in v:link(a,*v[1:-1].split('](',1))
  elif v.startswith('**'):a.add_run(v.strip('*')).bold=True
  elif v.startswith('*'):a.add_run(v.strip('*')).italic=True
  else:a.add_run(v)
d.add_heading('Дополнения и приложения',1)
for l in md.splitlines():
 if l.startswith(('Дополнение к № 47','**Нужно только приложение','В приложении Grund')):rich(l)
d.add_heading('Архивные источники без DOI',1)
for l in md.split('## Архивные источники без DOI')[1].split('## Семь первоочередных')[0].splitlines():
 if l.strip():rich(l)
out=p.with_name('Статьи_для_скачивания_09.docx')
d.save(out)
b=Document(out);urls={v.target_ref for v in b.part.rels.values()if v.reltype==RT.HYPERLINK}
assert len(rows)==86 and all(v['Ссылка'] in urls for v in rows)
assert [a.text.split()[1] for a in b.paragraphs if a.text.startswith('№ ')]==[v['№'].zfill(2)for v in rows]
print(out,len(urls))
