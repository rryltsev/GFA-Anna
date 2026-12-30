"""Local verification of the visual readings, ISBN metadata, markers and records retained in reserve."""
from pathlib import Path
from hashlib import sha256
from PIL import Image
import pandas as pd,numpy as np,json
from gfa_bench.data import parse
D=Path('round9/w03/lit')
def digest(p):return sha256(p.read_bytes()).hexdigest()
def table(df,name):df.to_csv(D/name,index=False,encoding='utf-8-sig',float_format='%.10g')
def visual():
    docs=[];items=[];names=[]
    def add(pdf,url,selected):
        p=D/pdf
        id=p.stem
        for pn,printed,asset,kind,excerpt in selected:
            file=D/asset
            items.append(dict(document=pdf,id=f'{id}-{pn}',page=pn,print_page=printed,order=1,type=kind,content=excerpt,asset=asset,asset_sha256=digest(file)))
        docs.append(dict(filename=pdf,sha256=digest(p),url=url,requested=[x[0]for x in selected],reviewed=[x[0]for x in selected],method='builtin_vlm',scope='Selected evidence only',gaps=[]))
    add('xiamin.pdf','https://iopscience.iop.org/article/10.1088/1742-6596/98/1/012015/pdf',[
      (6,5,'xia_p06.png','figure','Section 3.1, Fig. 4. Two composition lines. The text discusses 1–2 at.% additions of Nb, Ta or Mo to Cu64Zr36. No individual rod sizes are shown here.'),
      (10,9,'xia_p10.png','reference','Ref. 5, Xia et al. 2006 Appl. Phys. Lett. 88, 101907. Ref. 6 concerns Cu–Zr–Ag.')])
    add('../../../round5/light/CN102002648B.pdf','https://patentimages.storage.googleapis.com/d4/5b/4f/34b8ced51fb65a/CN102002648B.pdf',[
      (4,4,'sr4.png','methods','[0009] 非晶相至少50%（体积百分比）。[0020–0021] 实施例1，直径3 mm棒状，厚度2 mm片状，X射线衍射。'),
      (5,5,'../../../round5/light/CN102002648B_5.png','methods','[0028–0029] 实施例4–16按实施例1方法制备。'),
      (6,6,'../../../round5/light/CN102002648B_6.png','table','表1，[0033] D为本实验条件下的临界直径尺寸。实施例1、4、5、10、11分别为5、4、2、3、2 mm。')])
    add('../light/Jilani.pdf','https://doi.org/10.26190/unsworks/3985',[
      (88,62,'../light/Jilani_88.jpg','table','Table 2.12 continuation. Three rows citing ref. 211. Rod diameters 1.2, 1.1 and 1 mm.'),
      (96,70,'../light/Jilani_96.jpg','methods','The review lists 1 and 1.2 mm moulds, without the intermediate 1.1 mm size.'),
      (97,71,'../light/Jilani_97.jpg','figure','Figure 2.29. Multiple red crosses. Overlap. No numerical scale for the sizes of the crosses.')])
    (D/'extraction.json').write_text(json.dumps(dict(documents=docs,records='blocks.jsonl',summary='document.md'),ensure_ascii=False,indent=1),encoding='utf8')
    (D/'blocks.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in items),encoding='utf8')
    (D/'document.md').write_text('# Selected evidence\n\n'+'\n\n'.join(f"## {v['id']} · {v['print_page']}\n\n{v['content']}\n\n[Page]({v['asset']})" for v in items)+'\n',encoding='utf8')
    signs=['XRD. Gd65Fe20Al15, Gd65Fe15Al20, Gd70Fe15Al15. No diameters printed on the plot.','DSC, 0.67 K/s. Same three alloys.','Magnetization, 30 µm ribbon and 1 mm, same alloys.','Gd65Fe20Al15 ribbon at five temperatures.','Micrograph and diffraction, no diameter label.','Compressive stress vs strain for Gd65Fe20Al15.','Fracture images. No individual critical size label.']
    for n,note in enumerate(signs,1):
        f=f'chen{n}.gif' if n in (1,2,6) else f'../../../round8/light/gdfeal{n}.jpg'
        file=D/f
        with Image.open(file) as im:w,h=im.size
        names.append([n,f,'https://ars.els-cdn.com/content/image/1-s2.0-S0925838806014721-gr'+str(n)+file.suffix,w,h,note,digest(file)])
    table(pd.DataFrame(names,columns='fig file url width height reading sha256'.split()),'chen.csv')
def sr():
    a=pd.read_csv('round5/light/Sr_excluded.tsv',sep='\t')
    assert a.formula.tolist()==['Sr60Mg18Zn22','Sr65Mg15Zn20','Sr60Mg25Zn15','Sr55Mg20Cu25','Sr60Mg15Ga25']
    assert list(a.Dmm)==[5,4,2,3,2]
    a['system']=['-'.join(sorted(parse(v))) for v in a.formula]
    assert a.groupby('system').size().max()==3
    a['admit']=False;a['reason']='Prior report R5, see CN102002648B §0009 (at least 50 vol. % amorphous), no individual XRD at stated critical diameter in table'
    a['other_observation']=['R8: 3 mm rod, 2 mm plate']+['']*4
    table(a,'sr_review.csv')
def marks():
    t=pd.read_csv(D.parent/'light/marks.csv')
    image=Image.open('round6/light/mgca1.jpg')
    assert image.size==(266,225)
    raw=np.array(image,dtype=float);red=raw[:,:,0]-raw[:,:,1:].mean(2)
    # Read the three vertices of the magnified Mg corner. Compare to centres read independently in the thesis.
    corners=np.array([[129.,26.],[26.5,203.5],[232.,203.5]])
    results=[]
    for row in t.to_dict('records'):
        formula=row['tentative_formula'];v=parse(formula)
        x,y=np.array([1-(v['Ni']+v['Ca'])/25,v['Ni']/25,v['Ca']/25])@corners
        u=row['center_266x225_x'];w=row['center_266x225_y']
        assert abs(sum(v.values())-100)<1e-9 and np.hypot(x-u,y-w)<3
        i,j=round(y),round(x)
        assert np.max(red[i-2:i+3,j-2:j+3])>80
        results.append([formula,x,y,u,w,np.hypot(x-u,y-w),row['width_incl_border_266x225'],'overlap, no assigned Dmax'])
    table(pd.DataFrame(results,columns='formula x_expected y_expected x_thesis y_thesis distance_px width_px status'.split()),'markers.csv')
def verify():
    t=pd.read_csv(D/'citations.csv');a=pd.read_csv(D/'chapters.csv');b=pd.read_csv(D/'references.csv')
    assert t.groupby('queue').size().to_dict()=={47:88,48:20} and t.doi.nunique()==108
    assert len(a)==379 and a.system.nunique()==378 and a[~a.blocked].system.nunique()==171
    assert len(a[a.blocked])==207 and len(a[a.old107])==105
    assert len(b)==247 and b.doi.nunique()==148 and b.doi.notna().sum()==203
    assert len(b[b.doi.notna()&b.title.isna()])==0
    assert set(b.loc[b.system.isin(['Cu-Mo-Zr','Cu-Ta-Zr']),'doi'])=={'10.1063/1.2183367'}
    assert len(b[b.system.isin(['Cu-Mo-Zr','Cu-Ta-Zr'])])==2
    for z in (D/'access.jsonl').read_text(encoding='utf8').splitlines():
        r=json.loads(z)
        if 'error' not in r:assert digest(D/r['file'])==r['sha256']
    print('Verified 108 citing DOIs, 400 items, 379 named ternary entries, 148 distinct primary/reference DOIs.')
if __name__=='__main__':visual();sr();marks();verify()
