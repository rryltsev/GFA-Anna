"""Local, offline, lossless source row audit. Run from GFA_Benchmark."""
import hashlib, json, math, re
from pathlib import Path
from collections import Counter
from xml.etree import ElementTree as ET
from io import BytesIO
from zipfile import ZipFile
import pandas as pd
from .rcoff import sheet

P=Path('raw/bulk')
DATA=Path('data')
DOIS=dict(D06='10.18126/fs5e-kr15',D07='10.1038/s41598-022-15981-2',D08='10.1016/j.matdes.2026.116466',
          D09='10.1016/j.commatsci.2020.110230',D11='10.3390/met15070763',D20='10.1039/D2DD00026A',
          M07='10.48550/arXiv.2108.08766',D12B='10.6084/m9.figshare.15160197',D12W='10.6084/m9.figshare.15160197')
ELEMENTS=set('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split())
DOI_SWAP={'10.1016/j.jallcom.2007.02.114':'10.1016/j.msea.2006.12.028','10.1016/j.msea.2006.12.028':'10.1016/j.jallcom.2007.02.114'}

def clean(x):
    return '' if pd.isna(x) else str(x).strip()

def num(x):
    try: return float(x)
    except (ValueError,TypeError): return float('nan')

def composition(f):
    """Nested nominal atom percentages. An internal block must sum to 1 or 100."""
    f=re.sub(r'\s+','',f).translate(str.maketrans('₀₁₂₃₄₅₆₇₈₉','0123456789'))
    f=re.sub(r'(?<=\d),(?=[A-Z][a-z]?\d)', '', f)
    f=re.sub(r'(?<=[a-zA-Z])(\d+)/([1-9]\d*)',lambda m:str(int(m[1])/int(m[2])),f)
    level=[Counter()]
    braces=[]
    tokens=re.findall(r'[A-Z][a-z]?|\d+(?:\.\d+)?|[()\[\]{}]',f)
    if ''.join(tokens)!=f:raise ValueError('syntax')
    j=0
    while j<len(tokens):
        tok=tokens[j];j+=1
        if tok in '({[':
            braces.append(tok);level.append(Counter());continue
        if tok in ')}]':
            if not braces or '({['.index(braces.pop())!=')}]'.index(tok): raise ValueError('brackets')
            block=level.pop()
            scale=sum(block.values())
            if abs(scale-1)>0.00050000001 and abs(scale-100)>0.050000001: raise ValueError('nested_sum')
            block={k:v/scale for k,v in block.items()}
        elif tok in ELEMENTS:block={tok:1.}
        else:raise ValueError('element_or_token')
        if j<len(tokens) and tokens[j][0].isdigit(): coeff=float(tokens[j]);j+=1
        else:coeff=1.
        for k,v in block.items():level[-1][k]+=coeff*v
    if braces:raise ValueError('brackets')
    d=level.pop()
    total=sum(d.values())
    if not total: raise ValueError('empty')
    if abs(total-1)<=0.00050000001:total*=100; d={k:v*100 for k,v in d.items()}
    return {k:round(100*v/total,12) for k,v in sorted(d.items()) if v>0},total

def add(rows,src,idx,form,val,ref='',*,track=None,proto='unverified',geometry='unknown',fidelity='proxy',
        doi='',orig='',why='',temps=(),key='',**extra):
    form=clean(form); ref=clean(ref)
    try:
        c,s=composition(form)
        if abs(s-100)>0.050000001: c={};why='sum' if not why else why
    except ValueError as err:
        c={};s=None;why=why or str(err)
    system='-'.join(c.keys())
    if src in ['D06','M07','D12B'] and ref.startswith('10.'):
        orig=ref
        if ref in DOI_SWAP and system in ('Al-Co-Gd','Al-Gd-Ni','Nb-Ni-Zr'):
            extra['doi_discrepancy']='metadata_with_reversed_systems'
            orig=DOI_SWAP[ref]
    t=clean(val); op=re.match('^(<=|>=|>|<|≤|≥)',t)
    op=(op[0] if op else '')
    value=num(t[len(op):])
    if not math.isfinite(value) or value<=0: why=why or 'D_missing_or_nonpositive'
    low=0 if op in ('<','<=','≤') else value
    high=math.inf if op in ('>','>=','≥') else value
    series='|'.join([src,proto,key or ref,system])
    rows.append(dict(source=src,source_row=str(idx),formula=form,composition=json.dumps(c,sort_keys=True),track=track or src+'_proxy',
        series_id=series,low=low,high=high,open_low=int(op=='>'),open_high=int(op=='<' or high==math.inf),
        reference=ref,paper_doi=doi or DOIS.get(src,''),originating_doi=orig,protocol_id=proto,
        geometry=geometry,units='mm',fidelity=fidelity,exclusion_reason=why,sum_raw=s,system_bulk=system,
        **dict(zip(['Tg','Tx','Tl'],map(num,temps))),**extra))

def primary(rows):
    for r in pd.read_csv('inputs/bulk_primary.tsv',sep='\t',keep_default_na=False).itertuples():
        temps=[num(t)+(273.15 if r.temperature_unit=='C' else 0) for t in (r.Tg,r.Tx,r.Tl)]
        cone=r.source=='Park05'
        fid='lower_bound' if r.Dmm.startswith('>') else ('rod_tc' if r.source=='Zhang04' else 'critical_direct')
        add(rows,r.source,r.location,r.formula,r.Dmm,r.doi,doi=r.doi,orig=r.doi,
            track='cone' if cone else 'rod',proto=r.method,geometry='cone' if cone else 'rod',fidelity=fid,
            temps=temps,raw_file=r.file,page=r.page,characterization='XRD_as_cast',state='as_cast',mould='Cu')
        if r.source=='Zhang04':
            if r.location=='T1.3':
                assert abs(rows[-1]['sum_raw']-90)<1e-8
            add(rows,'Zhang04Fig',r.location,'Cu52.5Zr40Ga7.5' if r.location=='T1.3' else r.formula,r.Dmm,
                r.doi,doi=r.doi,orig=r.doi,track='Zhang04Fig_proxy',proto=r.method,geometry='rod',
                fidelity='tc_reconciled_F6_F7' if r.location=='T1.3' else 'rod_tc',
                temps=temps,raw_file=r.file,page=r.page,characterization='XRD_as_cast',state='as_cast',mould='Cu')
    # Independent digitizations and table vs plot check. Keep this sensitivity analysis separate.
    for panel,mg,cu,ds in [('a',25,[10,15,20,25,30,35,40,45],[.5,2,8,9,6,4,3.5,2.5]),
                           ('b',20,[10,15,20,25,30,35],[.5,2,4,3,8,.5]),
                           ('c',15,[15,20,25,30,35],[.5,4,2,3,.5]),
                           ('d',10,[20,25,35],[1,2,.5])]:
        for x,d in zip(cu,ds):
            # Conversion e/a=2-x_Cu. The extra point in (a) is at e/a=1.90, i.e. Cu10.
            doi='10.1016/j.jnoncrysol.2011.10.033'
            add(rows,'JiaoFig','2'+panel+'.'+str(x),f'Ca{100-mg-x}Mg{mg}Cu{x}',d,doi,track='JiaoFig_proxy',
                proto='injection_Cu',geometry='rod',fidelity='digitized_plot',
                raw_file='2012012016234473499.pdf',page=712,doi=doi,orig=doi,err_bar=.5,
                plot_text_conflict=int((panel in 'bc') and d>3))

def word07():
    with ZipFile(P/'D07_Dataset.docx') as z:
        root=ET.fromstring(z.read('word/document.xml'))
    def txt(e):return ''.join(z.text or '' for z in e.findall('.//{*}t')).strip()
    refs={s.split(']')[0]+']':s for s in map(txt,root.findall('{*}body/{*}p')) if s.startswith('[')}
    rows=[]
    for i,r in enumerate(root.findall('.//{*}tr')[1:],2):
        cells=r.findall('{*}tc')
        f,tg,tx,tl,d,ref=map(txt,cells)
        m=cells[-1].find('.//{*}vMerge')
        if not ref and m is not None and len(m.attrib)==0:ref=prev
        prev=ref
        rows.append(dict(word_row=i,formula=f,Tg=tg,Tx=tx,Tl=tl,D=d,ref=ref,citation=refs.get(ref,'')))
    return pd.DataFrame(rows)

def bulk_rows():
    rows=[]
    primary(rows)
    for i,r in pd.read_parquet(P/'D06.parquet').iterrows():
        why='Zmax_equals_Dmax' if r['Zmax_[mm]']==r['Dmax_[mm]'] else ''
        if r.Reference in {'10.4028/www.scientific.net/MSF.475-479.3415','10.1016/j.msea.2006.02.429'}:why='cone_in_original'
        if r.Reference=='10.1016/j.matlet.2004.09.049':why='only_lower_bound'
        add(rows,'D06',i,r.Composition,r['Dmax_[mm]'],r.Reference,temps=r[['Tg_[K]','Tx_[K]','Tl_[K]']],Zmax=r['Zmax_[mm]'],why=why,raw_file='D06.parquet')
    w=word07()
    w.to_csv(DATA/'bulk_D07_refs.csv',index=False)
    lookup={}
    for r in w.itertuples():
        lookup.setdefault((r.formula,num(r.D)),[]).append(r)
    fn='D07_Final Dataset.xlsx'
    for i,r in sheet(ZipFile(P/fn),1).iloc[1:].dropna(subset=['B']).iterrows():
        stripped=re.sub(r'\[\d+\]$', '',r.B)
        hit=lookup.get((stripped,num(r.W)),[])
        ref=hit[0].ref if len(set(h.ref for h in hit))==1 else ''
        add(rows,'D07',i,stripped,r.W,ref,temps=(r.C,r.D,r.E),raw_file=fn,
            xlsx_formula=r.B,xlsx_suffix=r.B[len(stripped):],
            word_rows=','.join(str(h.word_row) for h in hit),word_ref=hit[0].citation if ref else '',
            word_temperature_match=any(all(abs(num(a)-num(b))<1e-6 for a,b in zip((h.Tg,h.Tx,h.Tl),(r.C,r.D,r.E))) for h in hit))
    fn='D08_Appendix B.xlsx'
    for i,r in sheet(ZipFile(P/fn),1).iloc[1:].iterrows():
        add(rows,'D08',i,r.A,r.E,temps=(r.B,r.C,r.D),raw_file=fn)
    for i,r in pd.read_csv(P/'D09.csv').dropna(how='all').iterrows():
        add(rows,'D09',i+2,r.Alloy,r.Dmax,r['Ref.'],geometry='thickness_unspecified',raw_file='D09.csv')
    fn='D11_literature_data_all_with_references.xlsx'
    for i,r in sheet(ZipFile(P/fn),1).iloc[1:].dropna(subset=['C']).iterrows():
        add(rows,'D11',i,r.C,r.D,r.B,raw_file=fn)
    for i,r in pd.read_csv(P/'D20_data.csv').iterrows():
        why='' if r.GFA=='BMG' else 'class_'+r.GFA
        add(rows,'D20',i+2,r.composition,r.Dmax if not why else None,temps=(r.Tg,r.Tx,r.Tl),
            why=why,class_raw=r.GFA,D_raw=r.Dmax,raw_file='D20_data.csv')
    fn='M07_MDF_DMREF_Metallic_Glasses_v5.csv'
    for i,r in pd.read_csv(P/fn).iterrows():
        geom=clean(r.Type);method=clean(r.Casting) or 'unknown'
        reason='' if geom=='Rod' and method=='Melt Casting' and clean(r.DOI) else 'unconfirmed_rod_or_method_or_reference'
        if not pd.isna(r['Zmax_[mm]']):reason='Zmax_reported'
        if r.DOI=='10.1016/j.jallcom.2006.01.104':reason='wedge_in_original'
        if r.DOI in {'10.4028/www.scientific.net/MSF.475-479.3415','10.1016/j.msea.2006.02.429'}:reason='cone_in_original'
        if r.DOI=='10.1016/j.matlet.2004.09.049':reason='only_lower_bound'
        if r.DOI=='10.1016/j.msea.2006.06.053' and re.fullmatch(r'Ca[\d.]+Cu[\d.]+Mg[\d.]+',clean(r.Composition)):reason='secondary_CaCuMg_duplicate'
        add(rows,'M07',i+2,r.Composition,r['Dmax_[mm]'],r.DOI,geometry=geom or 'unknown',proto=method,
            temps=(r['Tg_[K]'],r['Tx_[K]'],r['Tl_[K]']),Zmax=r['Zmax_[mm]'],why=reason,raw_file=fn,
            raw_id=r['_id'],citation=r.Reference,characterization=r.Characterization,class_raw=r['Is_Amorphous?'],raw_origin=r.From)
    archive=Path('raw/rcoff/D12.zip')
    if archive.exists():
        book=ZipFile(BytesIO(ZipFile(archive).read('datasets/BMG_master - V2.xlsx')))
        for i,r in sheet(book,1).iloc[1:].iterrows():
            add(rows,'D12B',i,r.A,r.H,r.AE,temps=(r.Y,r.R,r.D),Zmax=r.Q,raw_file='D12.zip#BMG_master - V2.xlsx:1')
        for i,r in sheet(book,4).iloc[1:].iterrows():
            add(rows,'D12W',i,r.A,r.C if r.B=='BMG' else None,class_raw=r.B,D_raw=r.C,
                why='' if r.B=='BMG' else 'class_'+clean(r.B),raw_file='D12.zip#BMG_master - V2.xlsx:4')
    return pd.DataFrame(rows)

def main():
    d=bulk_rows()
    assert not d.duplicated(['source','source_row']).any()
    d.to_csv(DATA/'bulk.csv',index=False)
    e=d[(d.exclusion_reason=='') & (d.system_bulk.str.count('-')==2)]
    print(d.groupby('source').size(),e.groupby('source').size())
    print(e.groupby(['source','series_id']).size().loc[lambda x:x.ge(5)].to_string())
if __name__=='__main__':main()
