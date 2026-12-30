from dataio import *
from figures import figs
from zipfile import ZipFile
from xml.etree import ElementTree as ET
RUNTIME=P(os.environ.get('LIT_RUNTIME',str(P.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies')))
def create(c,out):
    if not (out/'GFA_LIT01_report.docx').exists():
        figs(out)
        python=RUNTIME/'python/python.exe'
        subprocess.run([str(python if python.exists()else sys.executable),'-B',L/'src/docbuild.py',out],env={**os.environ,'PYTHONPATH':'' if python.exists()else os.environ['PYTHONPATH']},check=True)
    if not (out/'GFA_LIT01_results.xlsx').exists():
        node=RUNTIME/'node/bin/node.exe'
        with (out/'environment/workbook.log').open('w',encoding='utf8')as f:
            subprocess.run([str(node if node.exists()else 'node'),L/'src/workbook.mjs',out],check=True,stdout=f,stderr=subprocess.STDOUT)
    with ZipFile(out/'GFA_LIT01_results.xlsx') as book:
        tabs=[i for i in book.namelist()if re.match(r'xl/worksheets/sheet\d+\.xml$',i)]
        assert len(tabs)==14
        count=0
        for name in tabs:
            t=ET.fromstring(book.read(name));assert not t.findall(".//{*}c[@t='e']")
            count+=len(t.findall('.//{*}f'))
    with ZipFile(out/'GFA_LIT01_report.docx')as doc:
        t=ET.fromstring(doc.read('word/document.xml'))
        n=len(t.findall('.//{*}footnoteReference'))
        assert n==13 and len(t.findall('.//{*}drawing'))==3
    dump(out/'environment/office.json',dict(worksheets=len(tabs),formulas=count,formula_errors=0,docx_footnotes=n))
