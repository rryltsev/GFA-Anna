"""Печатная версия report.md. Не входит в расчётные зависимости."""
from pathlib import Path
import sys,re
from html import escape
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle

BASE=Path(__file__).resolve().parent
if len(sys.argv)>1:
    fonts=Path(sys.argv[1])
else:
    import matplotlib
    fonts=Path(matplotlib.get_data_path())/'fonts/ttf'
for name,extra in [('Body',''),('Heavy','-Bold')]:
    pdfmetrics.registerFont(TTFont(name,str(fonts/f'DejaVuSans{extra}.ttf')))
pdfmetrics.registerFontFamily('Body',normal='Body',bold='Heavy',italic='Body',boldItalic='Heavy')
W,H=A4
pad=38
width=W-2*pad
ink='#142f43'
teal='#006d68'
muted='#435c70'
line='#c5d6dd'
def markup(t):
    t=escape(t,quote=False)
    def links(m):
        title,url=m.groups()
        if not url.startswith('https://'):
            return title
        return f'<link href="{url}" color="{teal}"><u>{title}</u></link>'
    t=re.sub(r'\[(.*?)\]\((.*?)\)',links,t)
    t=re.sub(r'\*\*(.*?)\*\*',r'<b>\1</b>',t)
    t=re.sub(r'([PR])_(HSS|HS|c)\b',r'\1<sub rise="2.3" size="7">\2</sub>',t)
    t=t.replace('А. В. Майоровой','А. В. Майоровой')
    for old in (' мм',' ат. %',' из 3',' ат.',' и ',' в ',' с ',' к ',' у '):
        t=t.replace(old,old.replace(' ','\xa0') if old.strip() not in 'ивску' else ' '+old.strip()+'\xa0')
    return t
def para(t,sz,lead,bold=False,color=ink):
    p=Paragraph(markup(t),ParagraphStyle('p',fontName='Heavy' if bold else 'Body',
                fontSize=sz,leading=lead,textColor=HexColor(color),splitLongWords=False))
    return p,p.wrap(width,H)[1]
def layout(text,page,sz):
    parts=[]
    for t in text.strip().split('\n\n'):
        if t.startswith('!['):
            path=BASE/t.split('](')[1][:-1]
            w,h=ImageReader(str(path)).getSize()
            parts.append(('image',str(path),h/w*(width+21),9))
        elif t.startswith('|'):
            rows=[[c.strip() for c in a.split('|')[1:-1]] for a in t.splitlines() if '---' not in a]
            parts.append(('table',rows,len(rows)*17.2,12))
        else:
            args=(t,sz,sz*1.35)
            if t.startswith('# '):
                args=(t[2:],19.8,23.5,True,ink)
            elif t.startswith('## '):
                args=(t[3:],13.4 if page==1 else 17,17.7 if page==1 else 21,True,ink)
            p,h=para(*args)
            parts.append(('para',p,h,8))
    return parts

def table(c,rows,y):
    offsets=[0,203,283,361,440,width]
    for i,row in enumerate(rows):
        is_head=i==0
        c.setFillColor(HexColor(ink if is_head else ('#e1f2ef' if i in (1,3) else
                    ('#f0f5f8' if i%2==0 else '#ffffff'))))
        c.rect(pad,y-17.2,width,17.2,stroke=0,fill=1)
        for j,txt in enumerate(row):
            strong=is_head or i in (1,3,5)
            color='#ffffff' if is_head else ink
            if j:
                c.setFillColor(HexColor(color))
                c.setFont('Heavy' if strong else 'Body',9.0)
                c.drawRightString(pad+offsets[j+1]-9,y-11.8,txt)
            else:
                p,h=para(txt,9.0,11,strong,color)
                p.drawOn(c,pad+8,y-13.8)
        y-=17.2

def publish():
    c=canvas.Canvas(str(BASE/'report.pdf'),pagesize=A4,invariant=True)
    c.setTitle('Проверка критерия стеклообразования А. В. Майоровой')
    c.setAuthor('Расчётная проверка GFA')
    pages=(BASE/'report.md').read_text(encoding='utf8').split('<!-- page -->')
    assert len(pages)==3
    for ip,text in enumerate(pages,1):
        title=['ОШИБКА ПРОГНОЗА','ДАННЫЕ И МЕТОДЫ','ВЫБОР ПЛАВОК'][ip-1]
        c.setFont('Heavy',8.4)
        c.setFillColor(HexColor(teal))
        c.drawString(pad,H-29,'СТЕКЛООБРАЗОВАНИЕ В ТРОЙНЫХ СПЛАВАХ')
        c.drawRightString(W-pad,H-29,title)
        c.setStrokeColor(HexColor(line))
        c.setLineWidth(.8)
        c.line(pad,H-39,W-pad,H-39)
        c.line(pad,37,W-pad,37)
        c.setFillColor(HexColor(muted))
        c.setFont('Body',8)
        c.drawString(pad,22,'Проверка § 2.3 диссертации А. В. Майоровой')
        c.drawRightString(W-pad,22,f'23.12.2026      /      {ip} из 3')
        y=H-52
        for i in range(18):
            size=10.95-.1*i
            parts=layout(text,ip,size)
            free=y-sum(h+space for _,_,h,space in parts)-43
            if free>=0:
                break
        assert free>=0,free
        print('page',ip,'font',size,'spare points',round(free,2))
        for kind,obj,h,gap in parts:
            if kind=='table':
                table(c,obj,y)
            if kind=='para':
                obj.drawOn(c,pad,y-h)
            if kind=='image':
                c.drawImage(obj,pad-10.5,y-h,width+21,h)
            y-=h+gap+min(5,free/(len(parts)-1))
        c.showPage()
    c.save()

if __name__=='__main__':
    publish()
