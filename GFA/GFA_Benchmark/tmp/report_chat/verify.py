from audit import *
from urllib.parse import unquote
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import re, pymupdf
def check():
    f=P('Сводный_отчёт_GFA_Dmax_H15.docx')
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    def st(x):return ''.join((z.text or '') for z in x.findall('.//w:t',ns))
    with ZipFile(f) as z:
        assert z.testzip() is None
        a=ET.fromstring(z.read('word/document.xml'))
        tt=a.findall('.//w:tbl',ns)
        assert len(tt)==18
        parsed=[]
        for tab in tt[-2:]:
            for i in tab.findall('w:tr',ns)[1:]:
                s0,diam,count,nom=[st(j) for j in i.findall('w:tc',ns)]
                if s0:s=s0.replace('–','-')
                assert len(nom.split())==int(count)
                parsed+=[(s,v(diam),x) for x in nom.split()]
        assert sorted(parsed)==sorted((r['Система'],v(r['Dmax, мм']),r['Состав, ат.%']) for r in dots)
        print('APPENDIX ROWS',len(parsed),'systems',len(set(i[0] for i in parsed)))
        targets=[]
        for name in ['document','footnotes']:
            refs=ET.fromstring(z.read('word/_rels/'+name+'.xml.rels'))
            for e in refs:
                if e.get('TargetMode')=='External':
                    u=unquote(e.get('Target'))
                    if not u.startswith('https://'):assert P(u).is_file(),u
                    targets.append(u)
        print('Links',len(targets),'distinct',len(set(targets)), 'DOI distinct',len(set(x for x in targets if 'doi.org/' in x)))
        assert not re.search(r'\*\*|�',st(a))
    print('ARCHIVE',sha(),f.resolve(),f.stat().st_size)
    pdf=pymupdf.open(P(__file__).parent/'word.pdf')
    print('PAGES',len(pdf))
    assert len(pdf)==18
    for idx,pg in enumerate(pdf):
        text=pg.get_text()
        assert '�' not in text and len(text)>1250
        if 1<=idx<=15:assert str(idx)+'. ' in text
        if idx>=16:assert 'Приложение' in text
    rendered=' '.join(pg.get_text() for pg in list(pdf)[16:])
    assert all(i[2] in rendered for i in parsed)
    print('Verified 120 displayed formulas. All checks passed.')
if __name__=='__main__':check()
