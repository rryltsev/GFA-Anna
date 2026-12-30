"""Local locator index for blind spots: embedded series, formulae in figure legends, references lacking indexed titles. No measured data admitted by regex."""
import re,unicodedata,collections,pymupdf
from round9.w13.common import *
from round9.w12.normalize import unpack
from round9.w11.abstracts import match
pymupdf.TOOLS.mupdf_display_errors(False)
pymupdf.TOOLS.mupdf_display_warnings(False)
normalize_text=lambda s:re.sub(r'\s+',' ',unicodedata.normalize('NFKC',s).translate(str.maketrans({c:'-'for c in '−–‐—‑'}))).strip()
main_re=re.compile(r'(?i)\b(?:rod[s]?|diameters?|cylind\w*|d\s*[-_]?\s*(?:max|c|cr))\b|临界直径|直径|стерж|диаметр|виливк|діаметр|棒状|丸棒|直徑')
glass_re=re.compile(r'(?i)amorph|glassy|metallic glass|glass[- ]?form|GFA|BMG|非晶|金属玻璃|аморф|стеклооб|склоутвор')
mm_re=re.compile(r'(?i)\d\s*(?:mm\b|мм|millimet|毫米|㎜)')
doi_re=re.compile(r'(?i)\b10[.]\d{4,9}/[-.A-Z0-9_:/()]{4,99}')
chem_re=re.compile(r'(?<![a-zA-Z])(?:[A-Z][a-z]?\s*(?:\d+(?:[.]\d+)?)\s*[-]?\s*){3,12}')
def run(files,block):
    out=[];refs=set();items=[];hits=[];seen={};dup=[]
    for k,file in enumerate(files,1):
        p=P(file);v=sha(p)
        if v in seen:dup.append([file,seen[v],v]);continue
        seen[v]=file;rows=[]
        try:
            with pymupdf.open(p) as f:
                if f.needs_pass:raise ValueError('password')
                for i,page in enumerate(f,1):
                    tx=normalize_text(page.get_text())
                    rows.append(tx)
        except Exception as e:
            out.append([file,v,len(rows),0,0,0,0,'cannot read '+type(e).__name__]);continue
        glass=sum(bool(glass_re.search(t))for t in rows)
        geo=sum(bool(main_re.search(t))for t in rows)
        mm=sum(bool(mm_re.search(t))for t in rows)
        out.append([file,v,len(rows),sum(len(t)>120 for t in rows),glass,geo,mm,'indexed'])
        if not glass:continue
        for i,s in enumerate(rows,1):
            geom=bool(main_re.search(s));unit=bool(mm_re.search(s))
            for m in doi_re.finditer(s):
                doi=m[0].lower().rstrip('.,:)')
                before=s[max(0,m.start()-320):m.start()]
                if not re.search(r'(?i)ternary|glass[- ]form|metallic glass|bulk glass|amorphous|critical (?:cast|dia|size)|高熵|非晶',before):continue
                refs.add((doi,file,i,int(bool(main_re.search(before))),int(bool(re.search('(?i)ternary|三元',before)))))
            for m in chem_re.finditer(s):
                formula=m[0].strip().rstrip('-').strip()
                try:a=unpack(formula)
                except ValueError:continue
                name='-'.join(a)
                if len(a)!=3 or name in block:continue
                near=s[max(0,m.start()-210):m.end()+210]
                items.append([file,i,m.start(),name,key(a),formula,int(geom),int(unit),int(bool(main_re.search(near))),int(bool(mm_re.search(near)))])
            if geom or unit:
                for name,form in sorted(set(match(s))):
                    if name in block or len(form)<5:continue
                    hits.append([file,i,name,form,int(geom),int(unit)])
    cols=['file sha256 pages text_pages glass diameter mm status','file original sha256','file page offset system composition formula geometry mm near_geom near_mm','file page system mention geometry mm','doi file page geo ternary']
    return [pd.DataFrame(z,columns=c.split())for c,z in zip(cols,[out,dup,items,hits,sorted(refs)])]
def evaluate(record=False):
    ds=get('pdf_unique').fillna('');ex=get('pdf_points');hits=get('pdf_systems');ref=get('pdf_refs')
    ban=set((R/'mining/excluded.txt').read_text().splitlines())|set(fixed().system)
    assert not ban&set(ex.system) and not ban&set(hits.system)
    assert ds.sha256.is_unique
    previous=[R/'Резерв.csv',W/'Резерв_01.csv']+[W/f'w{i:02}/Резерв_{i:02}.csv'for i in range(2,13)]
    prior={key(normalize(parse(v)))for p in previous for v in pd.read_csv(p,sep=';')['Состав, ат.%']}
    assert len(prior)==107
    ex['known']=ex.composition.isin(prior).astype(int)
    summary=ex.groupby(['system','file'],as_index=False).agg(n=('composition','nunique'),total=('formula','size'),first=('page','min'),last=('page','max'),geom=('geometry','sum'),mm=('mm','sum'),near=('near_mm','sum'),known_rows=('known','sum')).sort_values(['n','near'],ascending=False)
    save('pdf_index',summary,record)
    sources=[W/'w10/supp/literature.csv',W/'w11/abstracts.csv',W/'w12/alloys/network.csv']
    prev_doi={s.lower()for p in sources for s in pd.read_csv(p,keep_default_na=False).doi}
    ref=ref[~ref.doi.str.lower().isin(prev_doi)]
    ref=ref[ref.doi.str.startswith(('10.1016/','10.1063/','10.1007/','10.1088/','10.1103/','10.2320/','10.1017/','10.1109/','10.1038/','10.4028/','10.1080/','10.1002/'))]
    sub=ref.groupby('doi',as_index=False).agg(files=('file','nunique'),example=('file','first'),page=('page','first'),geometry=('geo','sum'),ternary=('ternary','sum')).sort_values(['ternary','geometry','files'],ascending=False)
    save('pdf_new_refs',sub,record)
    print('Local PDFs',len(ds),'pages',ds.pages.sum(),'points',len(ex),'systems',ex.system.nunique(),'unique compositions',ex.composition.nunique(),'reference leads',len(sub))
def main(record=False,search=False):
    if search:
        if record:
            files=sorted(p.as_posix()for name in ['raw','branch_H','expansion','round3','round4','round5','round6','round7','round8','round9']for p in P(name).rglob('*.pdf') if 'w13'not in p.parts)
            write(D/'pdf_list.json',files)
        else:files=js(D/'pdf_list.json')
        block=set((R/'mining/excluded.txt').read_text().splitlines())|set(fixed().system)
        for title,tab in zip(['unique','duplicates','points','systems','refs'],run(files,block)):save('pdf_'+title,tab,record)
    evaluate(record)
if __name__=='__main__':main('--record'in sys.argv,'--search'in sys.argv)
