"""Secondary vs primary, pixel and source checks. No network calls."""
from round9.w10.supp.screen import *
from round9.w10.supp.group import formatted
from PIL import Image
import scipy.ndimage as ndi
import numpy as np
import pymupdf as pm
W=D.parent.parent
L=next(P('expansion/rare').glob('Electron_band*.pdf'))
refs=[L,W/'catalog/leads.csv',P('data/bulk.csv'),P('round8/observations.csv')]
dups={**{f'3783_gr{i}.jpg':W/f'w08/cross/k9_g{i}.jpg'for i in range(1,5)},**{f'4702_gr{i}.jpg':P(f'round4/transition/IrEl{i}.jpg')for i in range(1,3)}}
def k(s):return key(normalize(parse(re.sub(r'\s+','',s))))
def log():
    a=load('literature')
    for i,row in formatted():a[i]=row
    logs=list(map(json.loads,(D/'access.jsonl').read_text(encoding='utf8').splitlines()))
    hits={};attempts=defaultdict(list);graphics=defaultdict(list)
    for x in logs:
        n=x['name']
        if x.get('status')==200:
            assert digest(D/n)==x['sha256'],n
            hits[n]=x
        else:assert '404'in x['error'],x['error']
        z=re.match(r'(\d+)_((?:mmc|gr).*)',n)
        if not z:continue
        i=int(z[1]);assert a[i]['pii']in x['url']
        if z[2].startswith('mmc'):
            attempts[i].append(z[2])
        elif n in hits:graphics[i].append(z[2])
    for v in load('archive'):assert digest(P(v['source']))==v['sha256']
    for p,n in dups.items():assert digest(D/p)==digest(n)
    out=[]
    for i in sorted(set(attempts)|set(graphics)):
        g=a[i]
        out.append([i,g['doi'],g['pii'],g['title'],'|'.join(attempts[i]),'|'.join(t for t in attempts[i]if str(i)+'_'+t in hits),'|'.join(sorted(graphics[i]))])
    write('coverage','index doi pii title attempted_mmc received_mmc figures',out)
    print('attempts / ok / 404 / distinct urls',len(logs),len(hits),len(logs)-len(hits),len(set(x['url']for x in logs)))
    print('works/mmc/retrieved/figs',len(out),len(attempts),sum(bool(z[5])for z in out),sum(map(len,graphics.values())))
    seen=set(x['id']for x in load('old_suppl'))
    for v in (6457,6487,6529,6533,6538):
        m=json.loads((D/f'a{v}.json').read_bytes())
        if not m:continue
        assert m[0]['resource_doi']==a[v]['doi'] and m[0]['doi']not in seen
        d=json.loads((D/f'aa{v}.json').read_bytes())['files'][0]
        assert hashlib.md5((D/d['name']).read_bytes()).hexdigest()==d['computed_md5']
def screen():
    a=load('extracted');assert len(a)==5074
    bad=[r['formula']for r in a if r['state']=='syntax'and len(set(re.findall('[A-Z][a-z]?',r['formula'])))<=3]
    assert bad==['Cu48Zr48Al4[49]'] and 'Al-Cu-Zr'in P('round8/mining/excluded.txt').read_text().splitlines()
    new=[r for r in a if r['state']=='candidate']
    old=defaultdict(set)
    for r in read(W/'catalog/leads.csv'):
        try:x=k(r['formula'])
        except ValueError:continue
        old[x].add(r['source']+'#'+r['row'])
    lookup={'Ag-Co-Lu':'suspect_see_Lu55Al25Co20','Cu-Mg-Sm':'Xi_confirmed_in_w02','Ca-Mg-Ni':'size_not_identified_Laws_09','Al-Fe-Sm':'crystalline_Fan2a','Al-Er-Ni':'Dc_Wu5_geometry_pending','Al-Co-Tm':'conflicting_sources_69'}
    assert len(new)==50 and len(set(r['key']for r in new))==31
    rows=[]
    for token in sorted(set(r['key']for r in new)):
        z=[r for r in new if r['key']==token]
        f=z[0]['formula'];s=z[0]['system'];assert k(f)==token
        flag=lookup.get(s,'RE55_series')
        if any(r['ref']=='[124]'for r in z):flag='Li_unverified_65'
        if any(r['diameter']=='0.02'for r in z):flag='20um_unverified'
        if s=='Al-Co-Sm':flag='conflict_1_or_4'
        rows.append([s,re.sub(r'\s+','',f),'|'.join(r['index']+'#'+r['row']+'='+r['diameter']for r in z),'|'.join(sorted(old[token])),flag])
    write('pending','system formula secondary_rows old_catalog diagnostic',rows)
    print('catalog links',sum(bool(r[3])for r in rows),'distinct systems',len(set(r[0]for r in rows)))
    src=pm.open(L);page=src[6]
    z=' '.join(page.get_text().split())
    b={k(r['formula']):r for r in read(P('round8/observations.csv'))if r['system']=='Ca-Mg-Pd'}
    xu={r['key']:r for r in a if r['ref']=='[91]'and r['system']=='Ca-Mg-Pd'}
    check=[]
    for j,(name,Z,dc) in enumerate(re.findall(r'(Mg[\d.]+Pd[\d.]+Ca[\d.]+) ([0-9.]+) ([0-9.]+|—) ',z),1):
        h=k(name)
        v=xu[h]
        assert float(v['diameter'])==float(Z) and dc!=Z
        assert (h in b)==(dc!='—')
        if h in b:assert float(b[h]['low'])==float(dc)==float(b[h]['high'])
        check.append([name,j,Z,dc,v['row'],v['diameter'],b.get(h,{}).get('obs_id','')])
    assert len(check)==len(xu)==10
    write('laws','formula T3_row Zc_mm Dc_mm Xu_row Xu_mm obs_id',check)
def charts():
    r=load('extracted')
    fig=Image.open(D/'3396_gr5_lrg.jpg').convert('L')
    mask=np.asarray(fig)<120;L,n=ndi.label(mask,np.ones((3,3)))
    # Select triangular markers by bounding box and fill, no values from secondary data in selector.
    yx=[]
    for i,(y,x) in enumerate(ndi.find_objects(L),1):
        area=int((L[y,x]==i).sum())
        if 290<x.start<1470 and 40<y.start<925 and 620<area<700 and 35<=x.stop-x.start<=39 and not(790<x.start<840 and y.start<145):
            yx.append([(x.stop+x.start-1)/2,y.start+np.where(L[y,x]==i)[0].mean()])
    assert len(yx)==9
    rows=[]
    # Read the second ordinate independently from Fig.4 circles using top/bottom midpoints.
    for f,(u,v),y in zip('Al86Ni9Y5 Al86Ni9Gd5 Al86Ni9Sm5 Al86Ni9Ce5 Al86Co9Y5 Al86Ni9La5 Al86Fe9Y5 Al86Ni9Er5 Al86Ni9Pr5'.split(),sorted(yx),[119.5,217.5,277.5,387,413.5,555.5,681,719,934]):
        D5=700-(v-117.5)*400/759
        D4=700-(y-109)*400/836
        assert abs(D4-D5)<2
        xu=next((z for z in r if z['ref']=='[76]'and z['key']==k(f)),{})
        if xu:assert abs(float(xu['diameter'])*1000-D4)<2.5
        rows.append([f,u,v,round(D5,2),y,round(D4,2),xu.get('row',''),xu.get('diameter','')])
    write('Wu_Dc','alloy x5 y5 Dc5_um y4 Dc4_um Xu_row Xu_mm',rows)
    # Peng, 2018, fig. 1 vs fig. 2 upper panels
    rows=[]
    for j,(co,sm,size)in enumerate(zip([10,10,9.5,9.5,9.5,9.5,9.5,9,9,8.5,8,7.5,7,8],[5,4.5,6.5,6,5.5,5,4.5,5.5,5,5,5,5,5,4.5],[34,27,33,33,31,29,66,35,38,41,33,32,31,33]),1):
        name=f'Al{100-co-sm:g}Co{co:g}Sm{sm:g}'
        assert len(parse(name))==3 and k(name)
        rows.append(['A'+str(j),name,'Fig.2a' if j<=7 else 'Fig.2b',size,'mixed'if j in (1,2,3,6,7)else 'glass'])
    write('peng','id formula locator ribbon_um Fig1',rows)
    assert digest(D/'S3.png')==hashlib.sha256(zipfile.ZipFile(D/'3630_mmc1.docx').read('word/media/image3.png')).hexdigest()
    image=np.array(Image.open(D/'gfa.png').convert('RGB'),dtype=int)
    rows=[]
    for u,v in zip([188,223,258,293,328,363,398,433,468,503,538,573,608,643,748],[606,562,389,216,129,129,129,216,216,302,389,433,476,476,606]):
        x0=(u-188.5)/70;d0=(649-v)*6/520
        d1=round(d0*2)/2
        assert abs(d0-d1)<.02
        y,x=np.indices(image.shape[:2])
        ring=(abs(np.hypot(x-u,y-v)-9.6)<1.6)&(image[:,:,0]-image[:,:,1]>54)
        assert ring.sum()>24
        rows.append([u,v,round(x0,3),round(x0*2)/2,round(d0,4),d1,4+int(u>188),ring.sum()])
    write('sulfur','u_crop v_crop S_raw S_at GFA_raw GFA_mm n_elements pixels',rows)
def main():
    union();log();screen();charts()
if __name__=='__main__':main()
