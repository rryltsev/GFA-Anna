from docx import Document
from docx.text.paragraph import Paragraph
from docx.shared import Pt,Inches,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH as PA, WD_TAB_ALIGNMENT as TA
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.style import WD_STYLE_TYPE
from docx.oxml import OxmlElement
from docx.oxml.ns import qn,nsmap
from docx.opc.part import Part
from docx.opc.packuri import PackURI
from docx.opc.constants import RELATIONSHIP_TYPE as RT,CONTENT_TYPE as CT
from lxml import etree as E
from urllib.parse import quote
import re
from pathlib import Path as P
import csv,json,os
out=P('round10/Анализ_84_статей.docx')
d=Document()
tface='Times New Roman'
grey='425B6A'
teal='115968'
color=RGBColor.from_string
def node(name,**kw):
    e=OxmlElement(name)
    for k,vv in kw.items():e.set(qn(k.replace('_',':')),str(vv))
    return e
def named(name,size,bd=False,col='000000',line=1.1,pre=0,post=6):
    if name not in d.styles:
        style=d.styles.add_style(name,WD_STYLE_TYPE.PARAGRAPH)
        style.base_style=d.styles['Normal']
    s=d.styles[name]
    s.font.name=tface
    s.font.size=Pt(size)
    s.font.color.rgb=color(col)
    s.font.italic=False;s.font.bold=bd
    rp=s.element.get_or_add_rPr()
    for t in list(rp):
        if t.tag in (qn('w:spacing'),qn('w:kern'),qn('w:lang')):rp.remove(t)
    rp.append(node('w:lang',w_val='ru-RU'))
    fonts=rp.rFonts
    for k in list(fonts.attrib):del fonts.attrib[k]
    for k in ('ascii','hAnsi','cs','eastAsia'):fonts.set(qn('w:'+k),tface)
    pp=s.paragraph_format
    pp.space_before=Pt(pre);pp.space_after=Pt(post);pp.line_spacing=line
    pp.widow_control=True
    for t in s.element.xpath('./w:pPr/w:pBdr'):t.getparent().remove(t)
named('Normal',12)
named('Title',18,True,line=1.04,post=9)
named('Heading 1',15,True,line=1.06,pre=12,post=7)
named('Heading 2',13,True,line=1.04,pre=7,post=5)
named('Caption',10.5,False,grey,1.04,4,5)
named('Table text',11,False,'162A34',1,0,0)
named('Footnote Text',10,False,'243743',1,1,0)
named('Detail',11,False,grey,1.04,4,5)
named('Page info',10,False,grey,1,0,0)
named('Math display',12,False,'000000',1.05,0,5)
d.styles['Caption'].paragraph_format.keep_with_next=False
sec=d.sections[0]; sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.left_margin=sec.right_margin=sec.top_margin=sec.bottom_margin=Inches(1)
sec.header_distance=sec.footer_distance=Inches(.51)
d.core_properties.title='Анализ 84 статей о критическом диаметре и кристаллических фазах'
d.core_properties.subject='Сравнение критериев по экспериментальным Dmax и анализ фазовой поправки H15'
d.core_properties.author='GFA Benchmark'
d.core_properties.keywords='металлические стёкла, Dmax, W, H, H15, тройные сплавы'
d.core_properties.comments=''
nt=Part(PackURI('/word/footnotes.xml'),CT.WML_FOOTNOTES, None, d.part.package)
d.part.relate_to(nt,RT.FOOTNOTES)
root=OxmlElement('w:footnotes',nsdecls={k:nsmap[k] for k in ['w','r']})
for i,x in [(-1,'separator'),(0,'continuationSeparator')]:
    k=node('w:footnote',w_id=i,w_type=x);root.append(k)
    a=node('w:p');k.append(a);b=node('w:r');a.append(b);b.append(node('w:'+x))
class Stub:
    part=nt
def field(p,cmd):
    r=p.add_run()
    r._r.append(node('w:fldChar',w_fldCharType='begin'))
    z=node('w:instrText');z.set(qn('xml:space'),'preserve');z.text=' '+cmd+' ';r._r.append(z)
    r._r.append(node('w:fldChar',w_fldCharType='separate'));r.add_text('1')
    r._r.append(node('w:fldChar',w_fldCharType='end'))
for foot in (False,True):
    hp=(sec.footer if foot else sec.header).paragraphs[0];hp.style='Page info'
    hp.paragraph_format.tab_stops.add_tab_stop(Inches(6.49),TA.RIGHT)
    if foot:
        hp.add_run('Критический диаметр и кристаллические фазы\t')
        field(hp,'PAGE');hp.add_run('  /  ');field(hp,'NUMPAGES')
    else:
        hp.add_run('GFA Benchmark').bold=True;hp.add_run('\tПолные тексты   •   Раунд 10')
def href(p,title,url,sz=None):
    if url.startswith('10.'):url='https://doi.org/'+url
    if not url.startswith('http'):
        assert P(url).is_file(),url
        url=quote(P(os.path.relpath(url,out.parent)).as_posix())
    rel=p.part.relate_to(url,RT.HYPERLINK,is_external=True)
    h=node('w:hyperlink',r_id=rel)
    rr=p.add_run(title);rr.underline=True;rr.font.color.rgb=color('104F74')
    if sz:rr.font.size=Pt(sz)
    h.append(rr._r);p._p.append(h)
def tx(p,t,sz=None,bd=False,col=None):
    if isinstance(t,tuple):href(p,*t,sz=sz);return
    if isinstance(t,list):
        for k in t:tx(p,k,sz,bd,col)
        return
    for j,k in enumerate(str(t).split('**')):
        if not k:continue
        r=p.add_run(k)
        if j%2 or bd:r.bold=True
        if sz:r.font.size=Pt(sz)
        if col:r.font.color.rgb=color(col)
def fn(p,t):
    i=len(root)-1
    b=p.add_run();b.font.superscript=True;b._r.append(node('w:footnoteReference',w_id=i))
    n=node('w:footnote',w_id=i);root.append(n);m=node('w:p');n.append(m)
    h=Paragraph(m,Stub());m.get_or_add_pPr().get_or_add_pStyle().val=d.styles['Footnote Text'].style_id
    r=h.add_run();r.font.superscript=True;r._r.append(node('w:footnoteRef'));h.add_run('  ');tx(h,t)
def src(title,path,loc=''):
    return ['GFA Benchmark, «',(title,path),'»'+(', '+loc if loc else '')+'.']
def p(t,n=None,sty='Normal',before=0,after=None):
    a=d.add_paragraph(style=sty);tx(a,t)
    if n:fn(a,n)
    if before:a.paragraph_format.space_before=Pt(before)
    if after is not None:a.paragraph_format.space_after=Pt(after)
    return a
def note(t,n=None):return p(t,n,'Detail')
def h(t):
    a=d.add_heading(t,1);a.paragraph_format.page_break_before=True
    a.paragraph_format.space_before=Pt(0)
    return a
def sub(t):return d.add_heading(t,2)
def tab(head,body,ws,right=(),size=11,pad=55,bold=(),highlight=()):
    assert len(head)==len(ws) and all(len(r)==len(ws) for r in body)
    widths=[Inches(6.49*i/sum(ws)) for i in ws]
    t=d.add_table(rows=0,cols=len(ws));t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False
    for c,wid in zip(t.columns,widths):c.width=wid
    prop=t._tbl.tblPr
    bord=node('w:tblBorders');prop.append(bord)
    for typ in ('top','bottom','insideH'):
        bord.append(node('w:'+typ,w_val='single',w_color=('CBD8DE' if typ=='insideH' else '92B0BB'),w_sz=4))
    mar=node('w:tblCellMar');prop.append(mar)
    for typ in ['top','left','bottom','right']:mar.append(node('w:'+typ,w_w=pad if typ in ('top','bottom') else 86,w_type='dxa'))
    for i,vals in enumerate([head]+list(body)):
        row=t.add_row()
        tr=row._tr.get_or_add_trPr();tr.append(node('w:cantSplit'))
        if not i:tr.append(node('w:tblHeader',w_val=1))
        for j,(c,vv,wi) in enumerate(zip(row.cells,vals,widths)):
            c.width=wi;c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            if not i or i in highlight:c._tc.get_or_add_tcPr().append(node('w:shd',w_fill='E1EDF2' if not i else 'E8F4F0'))
            a=c.paragraphs[0];a.style='Table text'
            a.alignment=PA.RIGHT if j in right else PA.LEFT
            if not i:a.paragraph_format.keep_with_next=True
            tx(a,vv,sz=size if i else min(size,10.5),bd=not i or j in bold or i in highlight,col='152E3F' if not i else None)
    return t
def fig(file,desc,cap,n=None):
    a=d.add_paragraph();a.paragraph_format.keep_with_next=True;a.paragraph_format.line_spacing=1;a.paragraph_format.space_after=Pt(0)
    a.alignment=PA.CENTER;pic=a.add_run().add_picture(file,width=Inches(6.49))
    pic._inline.docPr.set('descr',desc)
    p(cap,n,sty='Caption')
def mathline(*pieces):
    a=d.add_paragraph(style='Math display');a.alignment=PA.CENTER
    m=node('m:oMath');a._p.append(m)
    def term(el,t):
        for k in re.split(r'([A-Za-z]+)',t):
            if not k:continue
            r=node('m:r');el.append(r)
            pr=node('m:rPr');pr.append(node('m:sty',m_val='i' if k.isalpha() and k.isascii() else 'p'));r.append(pr)
            z=node('m:t');z.set(qn('xml:space'),'preserve');z.text=k;r.append(z)
    for piece in pieces:
        if isinstance(piece,str):term(m,piece)
        else:
            r=node('m:rad');m.append(r)
            prop=node('m:radPr');r.append(prop);prop.append(node('m:degHide',m_val=1))
            r.append(node('m:deg'));e=node('m:e');r.append(e);term(e,piece[0])
            if len(piece)>1:
                ss=node('m:sSup');e.append(ss);bb=node('m:e');ss.append(bb);term(bb,piece[1])
                exp=node('m:sup');ss.append(exp);term(exp,'2')
def fmt(x,digits=1,sign=False):
    return (f'{x:+.{digits}f}' if sign and x else f'{x:.{digits}f}').replace('.',',').replace('-','−')
def pct(x):return fmt(100*x)
def finish():
    nt._blob=E.tostring(root,encoding='UTF-8',xml_declaration=True,standalone=True)
    d.save(out)
    print(out, out.stat().st_size,len(d.tables),'tables',len(root)-2,'notes')
