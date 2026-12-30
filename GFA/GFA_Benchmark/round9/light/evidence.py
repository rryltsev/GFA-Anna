"""Index of PDF pages visually inspected in the local workspace. Partial evidence only."""
from pathlib import Path
import csv,sys,json,hashlib,urllib.parse
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'local_lib'))
import pymupdf as p
sources={x['name']:x for x in csv.DictReader(open(D/'sources.csv',encoding='utf-8-sig'))}
blocks=[]
docs=[]
def add(key,field):
    f=key+'.pdf'
    doc=p.open(D/f)
    assert hashlib.sha256((D/f).read_bytes()).hexdigest()==sources[f]['sha256']
    for i,page,ty,text in field:
        asset=f'{key}_{i}.jpg'
        assert (D/asset).is_file() and 1<=i<=len(doc)
        blocks.append(dict(id=f'{key}-p{i}',document=f,page=i,print_page=page,order=1,type=ty,content=text,asset=asset))
    docs.append(dict(filename=f,original=urllib.parse.urlparse(sources[f]['url']).path.split('/')[-1],url=sources[f]['url'],sha256=sources[f]['sha256'],pages=len(doc),requested=[x[0]for x in field],reviewed=[x[0]for x in field],gaps=[],method='builtin_vlm',scope='Evidence only, not a full transcription',reason='Local only, no external upload',checks='Read rendered original pages, equations, labels, composition and units. One evidence block per selected page.',assets=[x['asset']for x in blocks if x['document']==f]))
    doc.close()
add('Li08',[
 (2,1080,'title','S. Li et al., Journal of Non-Crystalline Solids 354 (2008), 1080–1088. DOI 10.1016/j.jnoncrysol.2007.08.022.'),
 (3,1081,'table','§2, suction casting under Ar into copper molds, cylindrical rods, X-ray diffraction. Table 2, dc (mm) for RE55Al25Co20: Pr 5, Nd 2, Tb 3, Dy 3. The Nd line in this table alone reads Co22, summing to 102%.'),
 (4,1082,'figure','§3.1, Fig. 1 XRD patterns and Fig. 2 DSC and DTA labels. Nd55Al25Co20. The figures support the composition, not new sizes.'),
 (5,1083,'text','§3.1 confirms Nd55Al25Co20 at 2 mm and Pr55Al25Co20 at 5 mm. Ce and Sm samples remain partially crystalline at 1 mm. The 1 mm table entries for these two are not exact full glass diameters.')])
add('REcn',[
 (1,337,'title','赵昆、罗强、汪卫华，稀土基块体金属玻璃，中国科学 G 辑，2008 年，第38卷，第4期，337–348。'),
 (4,340,'table','表2，Nd55Al25Co20 临界尺寸 dc = 2 mm。Pr、Tb、Dy 分别为 5、3、3 mm。文献 [32]，不是新的实验数据。'),
 (11,347,'reference','文献 [32] 为 Li 等人的 2008 年原始论文。')])
add('RE09',[
 (2,760,'table','Q. Luo and W.H. Wang, J. Non-Cryst. Solids 355 (2009), 759–775. Table 2 repeats the Co22 typo for Nd. Tm55Al25Co20 has a lower bound of at least 3 mm.'),
 (3,761,'text','§2.1, 2.2. Review of earlier compositions. Most modifications introduce a fourth element.')])
assert sources['Ren.pdf']['sha256']==sources['Ren2.pdf']['sha256']
add('Ren',[
 (1,301,'title','任英磊等，一种新型 Nd 基块体非晶合金，金属学报 40 (2004)，301–304。'),
 (2,302,'figure','实验方法与图1–2。铜模喷铸，试样长40 mm。Nd70−xFe30Znx 在直径1.5 mm时，x=3，6含晶态相，x=9为非晶。x=9在2.5 mm时仍为非晶，4 mm含大量晶态相。至少可以形成直径为2.5 mm的非晶合金。'),
 (3,303,'figure','图4，x=3，6，9的熔化结束温度分别为936 K，900 K和876 K。'),
 (4,304,'text','图5为母合金缓冷组织。结论（1）重申 Nd61Fe30Zn9 样品直径2.5 mm。')])
(D/'blocks.jsonl').write_text(''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),encoding='utf8')
(D/'document.md').write_text('# Local PDF evidence\n\n'+'\n\n'.join(f"## {b['document']} · p. {b['print_page']}\n\n{b['content']}\n\n![{b['id']}]({b['asset']})"for b in blocks)+'\n',encoding='utf8')
(D/'extraction.json').write_text(json.dumps(dict(documents=docs,schema=list(blocks[0]),files=['document.md','blocks.jsonl']),ensure_ascii=False,indent=2)+'\n',encoding='utf8')

