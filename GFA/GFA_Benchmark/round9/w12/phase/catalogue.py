"""Read local copies of public HathiTrust and ZDB records. No journal full text requests."""
from util import *
from xml.etree import ElementTree as ET
import html
def plain(p):
    t=(d/p).read_text(encoding='utf8')
    t=re.sub('(?is)<(script|style).*?</\\1>','',t)
    return ' '.join(html.unescape(re.sub('<[^>]*?>',' ',t)).split())
def sub(row,tag,code):
    return [v.text for v in row.findall(f'{{*}}datafield[@tag="{tag}"]/{{*}}subfield[@code="{code}"]')]
def ctl(row):return row.findtext('{*}controlfield[@tag="001"]')
targets={'RU79':('0568-5303','160571-9',['131334320X','1313343226','008541795'],['uc1.b4312026','uc1.b3220913']),
         'RU79e':('0036-0295','241469-7',['1314429264','146422406'],['uc1.b3612483']),
         'MSURu':('0579-9384','241428-4',['1314395467','1314395491','814589618'],['uiug.30112063580655','uc1.$b220449','uc1.$b696331','uiug.30112063581182','mdp.39015026399868']),
         'MSU88':('0027-1314','391074-X',['146842715','824313941'],['coo.31924055790384'])}
hold=[];vol=[];titles=[]
for key,(issn,zdb,nums,ids) in targets.items():
    fn=key+'ht.json'
    j=data(fn)
    if key=='MSURu':
        ids+= [r['htid'] for r in j['items'] if r.get('enumcron')=='v.27 (N.S.13)(1972)']
    for ident in ids:
        a=next(i for i in j['items'] if i['htid']==ident)
        assert a['usRightsString']=='Limited (search-only)'
        rec=j['records'][a['fromRecord']]
        assert issn in rec['issns']
        vol.append([key,issn,rec['titles'][0],a['orig'],a['enumcron'],ident,a['usRightsString'],a['itemURL'].replace('$','%24'),rec['recordURL'],fn,url(fn),sha(fn)])
    xml=key+'zdb.xml'
    f=ET.parse(d/xml)
    bib=next(b for b in f.findall('.//{*}record[@type="Bibliographic"]') if zdb in sub(b,16,'a') or zdb in sub(b,'016','a'))
    zlink='https://ld.zdb-services.de/resource/'+zdb
    titles.append([key,issn,zdb,ctl(bib),' / '.join(sub(bib,245,'a')),' / '.join(sub(bib,362,'a')),' / '.join(sub(bib,515,'a')),zlink,xml,url(xml),sha(xml)])
    for num in nums:
        r=next(v for v in f.findall('.//{*}record[@type="Holdings"]') if ctl(v)==num)
        lib=sub(r,852,'a')[0]
        sig=sub(r,852,'c')[0]
        period=sub(r,866,'a')
        assert period
        if key in ('RU79','MSURu'):
            cat=plain('HfNat_de.html' if key=='RU79' else 'LaNat_de.html')
            assert sig in cat and period[0] in cat
        hold.append([key,issn,zdb,lib,sig,period[0],' '.join(period[1:]),num,zlink,xml,sha(xml)])
assert any(r[4]=='v.28 (N.S.14)(1973)' for r in vol)
assert any(r[4]=='v.29 (1988)' for r in vol)
assert any(r[4]=='v.28 1973' for r in vol)
assert any(r[4]=='v.27 (N.S.13)(1972)'for r in vol)
save('ZDB_series.csv','key ISSN ZDB bibliographic_ID title numbering_362 notes_515 catalogue file XML_URL sha256',titles)
save('ZDB_holdings.csv','key ISSN ZDB ISIL shelfmark holdings remarks holdings_ID catalogue file sha256',hold)
save('HT_items.csv','key ISSN title owner volume htid access item_URL record_URL file API_URL sha256',vol)
print(len(titles),'series,',len(vol),'volumes,',len(hold),'catalog records')
