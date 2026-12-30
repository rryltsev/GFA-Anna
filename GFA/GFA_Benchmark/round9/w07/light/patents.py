from pathlib import Path as P
import csv,re,json
def docs(no):
    return P(no+'.html').read_text(encoding='utf-8')
def field(name,s):
    m=re.search('itemprop="'+name+'"[^>]*>([^<]+)',s)
    return m[1].strip() if m else ''
def save(f,header,data):
    with P(f).open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(header.split(','))
        w.writerows(data)
reviewed={
 'CN102002648B':'Sr60Mg18Zn22 previously in round8. Example 1, paras 0019–0021, Figs. 1–2. General criterion 50 vol.% in 0009. See Sr09+Sr12.',
 'CN104018100A':'Mg-Zn-Ca-Sr. Mg66Zn30Ca3Sr1 is quaternary. The Sr-free branch is masked.',
 'CN104213054B':'Biphasic Zr + RE liquids. No eligible Ca/Mg/Sr/Yb/Zn series found.',
 'CN106975747B':'Compositional screening by deposited gradients, EDS and microscopy. No measured series of limiting diameters located.',
 'CN107217218A':'Ca(75−x)Mg25Cux. Ca-Cu-Mg is masked.',
 'CN107868920B':'Example 1 melt-spun ribbons Ca57Mg19Ag24 and Ca57Mg15Ag18Zn10.',
 'CN112941383B':'Magnesium alloy reinforced with amorphous phase. No qualifying rod series.',
 'CN1403617A':'Multi-component Mg-Zn-Cu-Ag-Pd-RE. No qualifying ternary rod series.',
 'EP2042617B1':'Single roll thin strips and coatings.',
 'JP2001254157A':'Same application as JP3778763B2. Mg with Ln and two or more TM.',
 'JP2003129163A':'Paragraphs 0023–0027. Rod XRD at only 1 and 2 mm, original Tables 1–3 not displayed. No composition guessed.',
 'JP2015096474A':'Mg-Zn-Ca and Fe. Mg-Zn-Ca is masked, quaternary Fe is out.',
 'JP3778763B2':'Same application as JP2001254157A. Mg with Ln and two or more TM.',
 'JP6902796B2':'Linked US20190024223A1. Mechanically alloyed Ca-Mg-Zn powder.',
 'KR100382885B1':'Fourth-element addition to Mg-Cu-Y. Mg-Cu-Y masked.',
 'KR100638341B1':'Previously assessed in round5 and w03. 1–6 mm rods vs cones, no resolved numerical ternary rod series.',
 'KR100690281B1':'Iron based multi-element patent. No Ca/Mg series.',
 'KR100701029B1':'Table 1, Mg-Cu-Gd/Y, Mg-Ni-Nd/Gd, Mg-Zn-Ca are masked. Other compositions are multicomponent.',
 'KR100763495B1':'Iron based composition patent. No Ca/Mg series.',
 'KR20040102546A':'Ca-Mg-Zn is masked.',
 'KR20060027173A':'Predictive method, did not establish five new limiting diameters within a qualifying light ternary.',
 'US20050279427A1':'Same application as US8016955B2. Conical specimens and multicomponent alloys.',
 'US20070137737A1':'Linked to WO2004111283A1. Ca-Al plus Cu, Mg, Zn or Ag are masked.',
 'US20190024223A1':'Linked JP6902796B2, Ca-Mg-Zn powder.',
 'US4990198A':'Examples concern ribbon alloys. No numerical rod series.',
 'US5250124A':'Examples 3–4. 102 mm mould, 100 mm mean diameter ring, 2x2 mm section.',
 'US5348591A':'Ribbon samples, e.g. Mg85Zn12Ce3.',
 'US8016955B2':'Same application as US20050279427A1. Conical specimens and multicomponent alloys.'
}
rows=[]
for k,note in reviewed.items():
    s=docs(k)
    assert k in s
    m=re.search('<meta name="DC.title" content="([^"]+)"',s)
    rows.append([k,field('applicationNumber',s),field('priorityDate',s),m[1].strip() if m else '',json.loads(P(k+'.html.meta.json').read_text())['source'],note])
for a,b in [('JP2001254157A','JP3778763B2'),('US20050279427A1','US8016955B2')]:
    assert field('applicationNumber',docs(a))==field('applicationNumber',docs(b))!=''
assert field('priorityDate',docs('JP6902796B2'))==field('priorityDate',docs('US20190024223A1'))=='2016-03-31'
assert docs('JP2003129163A_ja').count('patent-image-not-available')==3
assert P('KR100638341B1.pdf').read_bytes()==P('../../../round5/light/KR100638341B1.pdf').read_bytes()
save('patent_checks.csv','publication,application,priority,title,url,screen',rows)
print(len(rows),'patent publications,',len({r[1] for r in rows}),'application numbers')
