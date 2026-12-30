"""Generate archive checklist, source log and integrity inventory offline."""
from local import *
from xml.etree import ElementTree as ET

def catalogue():
    z={
      'OldChem': ('0343-7329','1314008595 806015101','Haschke 1966, Rieger 1966'),
      'MhChem': ('0026-9247','131563872X 097716057','Jedlicka 1969'),
      'USSR': ('0002-337X','1313342580 008520119','Kuzma 1966, 1969'),
      'InMat': ('0020-1685','801289254','translation. Page numbers not verified'),
    }
    hits=[]
    for k,(iss,ids,why) in z.items():
        f=k+'zdb.xml'; cat=k+'ISIL.html'
        assert iss in txt(cat)
        rr=ET.parse(D/f)
        for a in rr.findall('.//{*}record[@type="Holdings"]'):
            uid=a.findtext('{*}controlfield[@tag="001"]')
            if uid not in ids.split():continue
            def fld(tag,code):
                return ' | '.join(v.text for v in a.findall('{*}datafield[@tag="'+tag+'"]/{*}subfield[@code="'+code+'"]'))
            item=[fld('852','a'),fld('852','c'),fld('866','a')]
            assert all(item)
            hits.append([k,iss,uid,*item,fld('866','z'),why,url(cat),f,url(f)])
    assert len(hits)==7
    save("libraries.csv","series ISSN ZDB_holding library shelf period caveats purpose catalogue file metadata",hits)
    hits=[]
    for k,keys in [('USSR','uc1.b3549337 uc1.b3549343 coo.31924056249695'),('InMat','osu.32435029792256')]:
        f=k+'ht.json'
        for i in data(f)['items']:
            if i['htid'] not in keys.split(): continue
            assert 'search-only' in i['usRightsString']
            hits.append([k,z[k][0],*[i[col] for col in ('htid','orig','enumcron','usRightsString','itemURL')],f,url(f)])
    assert len(hits)==4
    save('volumes.csv','series ISSN HathiID library period access URL file metadata',hits)

def requests():
    records={i['COD']:i for i in read('cif_index.csv')}
    requests=[]
    def ask(p,key,desc,loc,task,sys='B-Co-W'):
        iscod=key.isdigit()
        link=records[key]['URL'] if iscod else 'https://doi.org/'+doi(key)
        requests.append([sys,p,key,'' if iscod else doi(key),desc,loc,link,task])
    ask(1,'Has','H. Haschke, H. Nowotny, F. Benesovsky, Untersuchungen in den Dreistoffen {Mo,W}–{Fe,Co,Ni}–B','Monatshefte für Chemie 97 (1966) 1459–1468, esp. 1466. OldChem','Original diagram, experimental conditions and notes on B-rich phase')
    ask(1,'1511056','Yu. B. Kuzma, M. V. Chepiga, X-ray investigation of the tungsten-iron-boron and tungsten-cobalt-boron systems','Izv. Akad. Nauk SSSR, Neorg. Mater. 5 (1969), 40–43, start with USSR original','Check temperatures, extent, and attribution of WCoB. Fe record excluded')
    ask(1,'Jed','H. Jedlicka et al., Die Kristallstruktur des W3CoB3 ...','Monatshefte für Chemie 100 (1969), 844–850. MhChem','Degree of possible excess B and relation to 1966 W3CoB6')
    ask(2,'1511587','Yu. B. Kuzma, Yu. V. Voroshilov, New compounds with W2Cr21C6-type structure ...','Izv. Akad. Nauk SSSR, Neorg. Mater. 2 (1966), 652–653. USSR','W2Co21B6 preparation, temperature, solubility')
    ask(3,'Rie','W. Rieger et al., Die Kristallstruktur von W2CoB2 und isotypen Phasen','Monatshefte für Chemie 97 (1966), 378–382. OldChem','Occupancies and homogeneity of W2CoB2, optional')
    ask(3,'Ce_yat90','Kristallstruktur von Ce3Ga2 (Ce4.8Ga3.2)','J. Less-Common Met. 160 (1990), 229–235','Disputed Ce5Ga3. Binary only, not the ternary map','Ce-Cu-Ga')
    ask(3,'Yb_Horn','Hornstra and Buschow, The crystal structure of YbCu6.5','J. Less-Common Met. 27 (1972), 123–127','Precision of occupancies. Binary only','Cu-Mg-Yb')
    save('requests.csv','system priority key DOI bibliography locator URL reason',requests)

def inventory():
    hits=[];dup={}
    for k,v in sorted(src.items()):
        assert sha(k)==v['sha256']
        hits.append([k,url(k),sha(k),v['time'],v['size'],v['content_type'],v['status'],dup.get(sha(k),'')])
        if sha(k) not in dup:dup[sha(k)]=k
    save('sources.csv','file URL sha256 utc bytes mime http identical_to',hits)
    missing=[]
    for a in raw:
        if a.get('sha256'): continue
        k=a['path'];u=a['url'];why=''
        if '/cod/cif/1/51/09/' in u and not k.startswith('15109'):why='directory_mismatch'
        recovered={'COD_WCoB.csv':'COD_CoWB.csv','COD_WB.csv':'WB_COD.csv'}.get(k,k)
        missing.append([k,u,a['time'],a['status'],why,recovered if recovered in src else ''])
    save('unavailable.csv','attempt URL utc status diagnostic recovered_as',missing)
    out=sorted(f.name for f in D.iterdir() if f.is_file() and f.name!='manifest.csv')
    save('manifest.csv','file bytes sha256',([k,(D/k).stat().st_size,sha(k)] for k in out))
    print('Source files',len(src),'unique',len(dup),'unsuccessful attempts',len(missing),'total files before manifest',len(out))

if __name__=='__main__':
    catalogue()
    requests()
    inventory()
