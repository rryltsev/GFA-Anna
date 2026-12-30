"""Verify bibliographic locators against DNB/MARC21 and the official table of contents.
Also test a structural lead against earlier core and extended lists.
"""
from registries import D,rows,save,hash_file,norm
from xml.etree import ElementTree as ET
import json,re,pymupdf

def records(f):
    out={}
    root=ET.parse(D/f)
    for record in root.findall('.//{*}record'):
        ident=record.findtext('{*}controlfield[@tag="001"]')
        if not ident: continue
        fields={}
        for s in record.findall('{*}datafield'):
            fields.setdefault(s.attrib['tag'],[]).extend(t.text for t in s if t.text)
        out[ident]=fields
    return out
def toc():
    d=records('DNB_child.xml')
    ans=[]
    for volume,isbn,uid,tp,sys,s,p,s2,p2 in [
        (2,'9783527269426','881224421',2,'Ag-Mg-Yb','Ag-Mg-Tl',377,'Ag-Mg-Zn',379),
        (3,'9783527278886','900849878',1,'Al-C-La','Al-C-La',498,'Al-C-Mn',500),
        (4,'9783527278893','910657580',2,'Al-Co-Ho','Al-Co-Ho',198,'Al-Co-La',199)]:
        m=d[uid]
        url=f'https://d-nb.info/{uid}/04'
        assert isbn in m['020'] and url in m['856'] and f'Vol. {volume}.' in m['245']
        fn=f'TAtoc{volume}.pdf'
        with pymupdf.open(D/fn) as doc:
            seq=re.sub(r'\s+','',doc[tp-1].get_text())
        assert f'{s}{p}{s2}{p2}' in seq
        assert (sys in seq)==(sys==s)
        status='toc_entry' if sys==s else 'skipped_in_toc'
        ans.append([sys,volume,isbn,uid,m['264'][-1],status,s,p,s2,p2,
                    str(p) if p+1==p2 else f'{p}–{p2-1}' if s==sys else '',url+f'#page={tp}',fn,hash_file(D/fn)])
    for vol in (16,17,18):
        fn=f'DNB{vol}.xml'
        data=records(fn)
        assert len(data)==1
        [(ident,m)]=data.items()
        assert '856' not in m
        ans.append(['',vol,m['020'][0],ident,m['264'][-1],'no_856_in_record','','','','','',f'https://d-nb.info/{ident}',fn,hash_file(D/fn)])
    save('archive.csv','system volume isbn dnb year status toc_current start_page toc_next next_page request_pages source asset sha256',ans)
    print('Contents:',[x[:7] for x in ans])
def structures():
    coords=rows(D/'../../w13/phase_sites.csv')
    m=[x for x in rows(D/'binary_index.csv') if x['url']=='https://mpds.io/phase_id/688']
    assert len(m)==1
    b=m[0]
    assert b['edge']=='Al-Ho' and b['systems']=='Al-Co-Ho' and b['formula']=='Ho2Al17' and b['exact']=='0' and b['space_group']=='166'
    j=json.loads((D/'Ho_Al_o.json').read_bytes())
    desc=j['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']['description']['$']
    assert all(x in desc for x in ['8.5064','13.0642','4.8% for Ho2Al17','Th2Zn17'])
    c=json.loads((D/'Ho_Al_c.json').read_bytes())['message']
    assert c['DOI'].lower()=='10.1088/0022-3727/26/10/043' and c['page']=='1810-1813'
    x=[17/19,0,2/19]
    n=0
    for r in coords:
        if r['system']!='Al-Co-Ho':continue
        n+=1
        assert max(abs(a-float(r[f'x{i}'])) for i,a in enumerate(x,1))>1e-8
    assert n>=26
    save('structural_candidates.csv','system formula x1 x2 x3 T_K status add_to_core a_A c_A R_pct SG_MPDS pearson_MPDS doi source locator asset sha256 catalogue nearest_core delta_Al_pp n_prior_checked',[
        [b['systems'],b['formula'],*x,'','structure_only',0,8.5064,13.0642,4.8,b['space_group'],b['pearson'],c['DOI'],'https://doi.org/'+c['DOI'],'Andrecut et al. 1993 pp.1810–1813, abstract','Ho_Al_o.json',hash_file(D/'Ho_Al_o.json'),b['url'],b['closest_core'],b['delta_x1_pp'],n]
    ])
    print('Ho2Al17 unique vs. prior points',n)
if __name__=='__main__':
    toc()
    structures()
