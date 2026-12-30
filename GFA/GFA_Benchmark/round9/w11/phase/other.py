"""Textual constraints and non-merged alternatives for Al-Fe-Gd. Visual transcription for Sm.
Binary checks for Ir-Ni-Ta. No metrics or fit.
"""
from util import *
import pymupdf
from zipfile import ZipFile
from xml.etree import ElementTree as ET

def abstract(key):
    t=data(key+'_o.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']['description']['$']
    return ''.join(t.split())
g='Al-Fe-Gd'
src='Gd13_o.json'
doi='10.1007/s11669-013-0222-5'
article='https://doi.org/'+doi
body='https://www.researchgate.net/publication/274135902_Al-Fe-Gd_Aluminum-Iron-Gadolinium'
for phrase in ['entireisothermalsection','773K','Al8+xFe4-xGd','0.951','1.245','19single-phase','40binary-phase','20ternary-phase']:
    assert phrase in abstract('Gd13'),phrase
assert 'GdFe4+x Al8−x' in data('Gd13_c.json')['message']['reference'][51]['unstructured']
assert data('Gd13_oa.json')['open_access']['is_oa']==False
def row(key,i,formula,kind,loc,link=article,doc=src,tk=773):
    return [g,tk,key,i,formula,*np.round(frac(formula,g),11),kind,loc,link,doc,sha(doc) if doc else '']
grows=[row('tau1',0,'Al10Fe2Gd','reported','Feng 2013 abstract, stoichiometric in indexed excerpt'),
       row('tau2',0,'Al8Fe4Gd','both_versions','Feng 2013 abstract at x=0 and indexed excerpt'),
       row('tau2',1,'Al6Fe6Gd','conditional_fulltext_needed','Feng 2013 indexed excerpt on Raghavan citation page, cf. Feng ref.52',body,'Gd13_c.json'),
       row('lambda',0,'Al1.049Fe0.951Gd','reported','Feng 2013 abstract, 31.7 at% Fe'),
       row('lambda',1,'Al0.755Fe1.245Gd','reported','Feng 2013 abstract, 41.5 at% Fe')]
assert np.allclose([grows[3][6],grows[4][6]],[.317,.415])
alt=[row('tau2_abstract',i,formula,'abstract_only','Feng 2013 abstract, x='+str(i*2)) for i,formula in enumerate(['Al8Fe4Gd','Al10Fe2Gd'])]
assert alt[1][5:8]==grows[0][5:8]
old='https://www.chemistry.tj/images/dissert/hakimov_a_diss.pdf#page=14'
for key,a,b in [('lambda_old','GdFeAl','GdFe1.4Al0.6'),('Fe2Gd_old','GdFe2','GdFe1.7Al0.3'),('Al2Gd_old','GdAl2','GdAl1.15Fe0.85')]:
    for i,f in enumerate([a,b]):
        alt.append(row(key,i,f,'secondary_OCR_check_only','Hakimov p.14 & Bannykh 1986 fig.109, Gd up to 1/3',old,'',773.15))
cols='system T_K phase index formula xAl xFe xGd status locator URL corroborating_file sha256'
save('Gd773.csv',cols,grows)
save('Gd773_options.csv',cols,alt)

# Table 3, positional coordinates are in a unit cell, not composition space.
sm='CMA0201.pdf'
with pymupdf.open(sm) as p:
    assert len(p)==8 and '1 month' in p[1].get_text()
    for v in ['12.8263','7.5192','9.4054','0.0675']:assert v in p[1].get_text()
    for v in ['0.33820','0.3281','0.1661','0.1018','0.5408','0.126']:assert v in p[3].get_text()
smdoi=data('CMA_doi.json')['message']['items'][0]['DOI']
assert smdoi=='10.30970/cma4.0201'
sites=[('Sm','8g','0.33820(16)','0.3331(4)','1/4'),('Co1','8e','0.3281(5)','0','0'),('Co2','4a','0','0','0'),('Al1','16h','0.1661(7)','0.1680(12)','0.0698(6)'),('Al2','8g','0.1018(8)','0.4424(12)','1/4'),('Al3','8f','0','0.334(2)','0.5408(9)'),('Al4','4c','0','0.126(2)','1/4')]
tot=np.array([sum(int(w[:-1]) for site,w,*_ in sites if site.startswith(e))for e in ['Al','Co','Sm']])
assert np.array_equal(tot,[36,12,8])
save('Sm_sites.csv','site Wyckoff u v w locator DOI URL sha256',[[*row,'Table 3, p.246',smdoi,url(sm,4),sha(sm)] for row in sites])
z=frac('Sm2Co3Al9','Al-Co-Sm')
assert np.allclose(z,tot/tot.sum())
save('Sm873.csv','system T_K phase formula xAl xCo xSm status locator DOI URL sha256',[['Al-Co-Sm',873.15,'oS56_Cmcm','Sm2Co3Al9',*np.round(z,11),'PXRD after quench, not a solubility range','p.244,246 Tables 2,3 Fig.1a',smdoi,url(sm,2),sha(sm)]])
# Read publisher XLSX as plain zipped XML only. No external links, formulas, data connections or macros run.
with ZipFile(d/'Hall25_m2.xlsx') as book:
    texts=[''.join(p.text or '' for p in s.findall('.//{*}t')) for s in ET.fromstring(book.read('xl/sharedStrings.xml'))]
    row=ET.fromstring(book.read('xl/worksheets/sheet1.xml')).find(".//{*}row[@r='4043']")
    x=[texts[int(t)] if t and a.attrib.get('t')=='s' else t or '' for a in row.findall('{*}c') for t in (a.findtext('{*}v'),)]
assert x[:7]==['Pt8Ti','tI18','-','139, I4/mmm','NI8X','Ni8(Mo,Ta)','MoNi8, Ni8Ta']
assert 'below570°C' in abstract('Ni70')
assert 'Ni8Tadidnotexist' in abstract('Ni18')
save('Ni8Ta.csv','system phase condition status file locator DOI URL sha256',[
    ['Ni-Ta','Ni8Ta',temp,status,name,locator,'10.'+id,url(name),sha(name)]
    for temp,status,name,locator,id in [
    ('aged below 570 C after quench','observed order','Ni70_o.json','Larson et al. abstract','1007/BF02811559'),
    ('quenched and aged','nucleation','Zhao72_o.json','Larson et al. abstract','1016/0025-5416(72)90008-0'),
    ('binary calculated','included','Zhou_1.jpg','S.H. Zhou et al. Fig.1a-c','1016/j.calphad.2009.06.006'),
    ('binary input for comparison','included','Ni18_1.jpg','C. Zhou et al. Fig.1','1016/j.tca.2018.06.011'),
    ('as-cast and annealed','not found by authors','Ni18_o.json','C. Zhou et al. abstract','1016/j.tca.2018.06.011'),
    ('binary patterns B1 to B3','fcc Ni','Ni18_7.jpg','C. Zhou et al. Fig.7b','1016/j.tca.2018.06.011'),
    ('binary reassessed','absent from final model','Ni18_9.jpg','C. Zhou et al. Fig.9','1016/j.tca.2018.06.011'),
    ('phase data only','Pt8Ti tI18','Hall25_m2.xlsx','Hallstedt mmc2, Sheet1 A4043:G4043','1016/j.calphad.2025.102833')]])
print('Gd ternary candidates:',len(grows),'conditional point included. Sm cell:',tot,'Ni8Ta:',x)
