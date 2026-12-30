"""Make a lookup table of the actual downloads used and what was checked."""
import json, hashlib, csv
from pathlib import Path
d=Path(__file__).resolve().parent
data={r['path']:r for r in map(json.loads,(d/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()) if r['status']==200}
rows=[]
def add(system,doi,name,location,role):
    r=data[name]
    assert hashlib.sha256((d/name).read_bytes()).hexdigest()==r['sha256']
    rows.append([system,doi,name,location,role,r['url'],r['sha256']])
for z in json.loads((d/'dyset_m.json').read_text(encoding='utf-8-sig')):
    if z['filename'] in {'checkcif_Dy3Co4Al12.pdf','Dy3Co4Al12_archive.cif'}:
        assert z['content_details']['sha256_hash']==data[z['filename']]['sha256']
s='Co-Ni-Ta'
for doi,meta,targets in [
 ('10.1016/j.jallcom.2016.12.397','Sha17_c',[
 ('ShaLarge13.jpg','Fig.13, 1375 K','all 10 single-phase fields'),
 ('ShaLarge15.jpg','Fig.15, 1200 K','all 9 single-phase fields'),
 ('ShaLarge16.jpg','Fig.16, gamma boundary vs at.% Co','temperature and axis cross-check')]),
 ('10.1016/j.intermet.2019.02.002','CNT19_c.json',[
 ('CNT19_o.json','abstract','method and number of fields'),
 ('largeS0966979518311439-15.jpg','Fig.15, 1473 K','two printed fields and phase endpoint markers'),
 ('C1911.jpg','Fig.11','liquidus projection excluded')]),
 ('10.1016/j.intermet.2017.11.005','CNT18_c.json',[
 ('CNT18_o.json','abstract','diffusion multiples, EPMA and EBSD'),
 ('largeS0966979517306283-10.jpg','Fig.10a at 900 deg C','two dashed fields only. Fig.10b includes Shaipov 927 deg C'),
 ('largeS0966979517306283-11.jpg','Fig.11b at 800 deg C','two dashed fields only. Fig.11a micrograph')]),
 ('10.1016/j.calphad.2019.101649','Cal19_c.json',[
 ('CalLarge6.jpg','Fig.6 at 1473 K','calculated solid lines. Experimental dotted tie lines from Zhou et al. [28]'),
 ('CalLarge7.jpg','Fig.7 a 1375 K, b 1200 K','calculated solid lines. Experimental dotted tie lines from Shaipov et al. [27]'),
 ('CalLarge8.jpg','Fig.8 a 1173 K, b 1073 K','calculated solid lines. No experimental dotted tie lines at high Ta')]),
 ('10.1016/j.jallcom.2006.01.018','CNT06_c.json',[('C065.jpg','Fig.5','earlier study, excluded from digitization')])]:
    meta_doi=json.loads((d/meta).read_text(encoding='utf-8-sig'))['message']['DOI']
    assert meta_doi.lower()==doi.lower()
    add(s,doi,meta,'Crossref','bibliography')
    for p,l,m in targets:add(s,doi,p,l,m)
for system,names in [(s,['codbNi-Ta-Co.csv','codbNi-Ta.csv','codbTa-Co.csv']),('Ag-P-Pt',['codbAg-Pt-P.csv','codAg-P.csv','codP-Pt.csv']),('Al-Co-Dy',['codbAl-Co-Dy.csv','codCo-Dy.csv','codAl-Dy.csv'])]:
    for name in names:add(system,'',name,'COD exact element count','database search, no equilibrium criterion')
for doi,fn,what,role in [
 ('10.1016/j.intermet.2017.07.005','Dy3412_c.json','Crossref','annealing in publisher text'),
 ('10.17632/pjk3gshszy.2','dyset_m.json','files','independent DOI file hashes'),
 ('10.17632/pjk3gshszy.2','Dy3Co4Al12_archive.cif','atom_site Al4 Co4','shared occupancy refined by single-crystal XRD'),
 ('10.17632/pjk3gshszy.2','checkcif_Dy3Co4Al12.pdf','p.1','checkCIF analysis'),
 ('10.17632/pjk3gshszy.2','1548777.cif','atom_site','duplicate of author CIF'),
 ('10.1063/1.344838','1523889.cif','atom_site Co1 Co2 Al1 Al2','model composition only'),
 ('10.1103/PhysRevMaterials.2.084406','Dy239.pdf','p.2 Sect.II, Fig.1','single crystal experiment'),
 ('10.1016/j.jmmm.2025.173290','Dy111.jpg','Fig.1','refined powder XRD'),
 ('10.1063/1.3335815','Dy111neutron_c.json','Crossref','neutron structure, table in online article'),
 ('10.1515/znb-2018-0153','Dy6_o.json','abstract','nominal family Gd-Tm'),
 ('10.1016/S0925-8388(02)00848-4','Dy2CoX_c.json','Crossref','series of compositions from publisher abstract')]:
    add('Al-Co-Dy',doi,fn,what,role)
for doi,fn,what,role in [
 ('10.1515/ijmr-1970-610806','ElBdirect.json','Crossref','possible source for handbook 5603, needs table'),
 ('10.1515/ijmr-1971-620907','ElB71direct.json','Crossref','possible source for handbook 6345, needs table'),
 ('10.1016/j.jssc.2019.05.009','PtRef_c.json','Crossref message.items[0].reference bib3','reference to Pd5TlAs structural family only')]:
    add('Ag-P-Pt',doi,fn,what,role)
with (d/'locators.csv').open('w',encoding='utf-8-sig',newline='') as handle:
    out=csv.writer(handle)
    out.writerow('system DOI file locator purpose source_URL sha256'.split())
    out.writerows(rows)
print('Checked local files for',len(rows),'records. Both deposited Dy files match Mendeley SHA256.')
