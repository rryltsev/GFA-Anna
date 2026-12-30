"""Provenance audit only. Numerical predictions and final scores are not read."""
from pathlib import Path
import json,hashlib,html
import pandas as pd
from collections import Counter
from .bulk import DATA, P, DOIS, DOI_SWAP

def read(path):return json.loads(Path(path).read_text(encoding='utf8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def dump(path,x):Path(path).write_text(json.dumps(x,indent=1,ensure_ascii=False),encoding='utf8')
def validate():
    path=Path('inputs/bulk_closed.json')
    assert sha(path)==Path('inputs/bulk_closed.sha256').read_text().split()[0]
    for f,h in read(path)['registered_sha256'].items():
        assert sha(f)==h, f
    d=pd.read_csv('data/bulk.csv',dtype=str,keep_default_na=False)
    assert len(d)==read(path)['source_row_count']
    return d

def sources(d):
    rows=[json.loads(r) for r in (P/'download.jsonl').read_text(encoding='utf8').splitlines()]
    archive=read('raw/rcoff/D12.zip.meta.json')
    archive.update(path='raw/rcoff/D12.zip',status='ok',date=archive['utc'])
    rows.append(archive)
    schemas={'D06.parquet':'Composition, Reference, Tg, Tx, Tl, Zmax, Dmax','D07_Final Dataset.xlsx':'Sheet1, A:W, No., Alloy, Tg, Tx, Tl, X1–X17, Y(Dmax)',
        'D07_Dataset.docx':'Table 1. Alloy, Tg, Tx, Tl, Dmax, Ref.; EN.CITE references',
        'D08_Appendix A.xlsx':'Sheet1, model performance by metric; 2 header rows',
        'D08_Appendix B.xlsx':'Sheet1, Alloy, Tg, Tx, Tl, Dmax',
        'D09.csv':'ID, Ref., Alloy, Dmax, elemental columns (25); one blank separator skipped',
        'D11_DS1_DS2.csv':'DS1 plus CALPHAD descriptors (44 columns), not additional observations',
        'D11_DS3_magpie.csv':'DS3, Magpie, alternative features of the same dataset',
        'D11_literature_data_all_with_references.xlsx':'data_all, ID, Ref., Alloy, Dmax, elemental columns, bibliography',
        'D20_data.csv':'composition, Dmax, GFA, Tg, Tx, Tl','D20_data.xls':'Sheet1, six columns, cached class codes do not match CSV',
        'M07_MDF_DMREF_Metallic_Glasses_v5.csv':'28 columns, composition, reference, DOI, phase, method, geometry, Dmax, Zmax, temperatures, origin',
        'M07_features_dmax_cts.csv':'comp,dmax,tg,tprime,taprime,tprimeextrap,tstar,ta,tstarextrap,tl; MD inputs only',
        'D07_resultbest17.xlsx':'143 triples of ID, measured and predicted D, then 3 summaries',
        'D07_17-based(RFR).ipynb':'Five notebook cells. Read as JSON; never executed.',
        'D07_Kfold-RFR_for_computing_Overfiting.ipynb':'Five notebook cells. Read as JSON; never executed.',
        'D12.zip':'BMG_master - V2.xlsx. Worksheets 1 and 4. 606 rows with 31 columns. 8415 rows with composition, class, Dmax, dTx.'}
    counts={'D07_Dataset.docx':713,'D08_Appendix A.xlsx':13,'D11_DS1_DS2.csv':495,'D11_DS3_magpie.csv':495,
            'D20_data.xls':6639,'M07_features_dmax_cts.csv':21,'D12.zip':9021,'D07_resultbest17.xlsx':143,
            'D07_17-based(RFR).ipynb':5,'D07_Kfold-RFR_for_computing_Overfiting.ipynb':5}
    pdf=pd.read_csv('inputs/bulk_primary.tsv',sep='\t',dtype=str,keep_default_na=False)
    pdfmap={g.file.iloc[0]:k for k,g in pdf.groupby('source')}
    urls={}
    seen=set()
    for row in rows:
        f=Path(row['path']);name=f.name
        key=pdfmap.get(name,'Zhang04' if name=='45_2_532_en.pdf' else name[:3])
        row['source']=key
        row['doi']=DOIS.get(key,{'D05':'10.18126/M2662X','D10':'10.18154/RWTH-2023-09114','D12':'10.6084/m9.figshare.15160197'}.get(key,''))
        if key in set(pdf.source):row['doi']=pdf[pdf.source.eq(key)].doi.iloc[0]
        row['license']={'D06':'other (card)','D07':'MIT (repo); third-party experimental data not re-licensed here',
                        'D09':'CC BY 4.0, version 5','D10':'CC0 (registry); no file retrieved'}.get(key,'not confirmed')
        row['usage']='local research and audit only; do not redistribute without checking terms'
        row['version']=row.get('etag') or ''
        if key=='D06' and '_cr_' not in name:row['version']=read(P/'D06_meta.json')['sha']
        if key=='D05':row['version']='pub_14_ward_machine_v1.2'
        if key=='D09':row['version']='v5'
        if key in ('M07','D11','D20'):row['version']=read(P/f'{key}_tree.json')['sha']
        if key in ('D07','D08'):
            for o in read(P/f'{key}_meta.json'):
                if name==key+'_'+o['name']:row['version']=o['sha']
        if '_cr_' in name:row['doi']=row['url'].split('/works/')[-1]
        if row['status']=='ok':
            assert f.is_file() and sha(f)==row['sha256'],str(f)
            seen.add(f)
            if f.parent==P:urls[name]=dict(url=row['url'],sha256=row['sha256'])
            if key=='D10' and row['size']==248:row['status']='challenge_html_not_data'
            row['schema']=schemas.get(name,'metadata or access response')
            row['rows']=counts.get(name,int(d.raw_file.eq(name).sum()) if name in schemas else '')
            if f.suffix.lower()=='.pdf':
                row['schema']='Primary publication; count = rows inspected for ternary rod/cone audit (see bulk_pdf_manifest.json)'
                row['rows']=int(pdf.file.eq(name).sum())
    assert seen.issuperset(x for x in P.iterdir() if x.name!='download.jsonl')
    pd.DataFrame(rows).to_csv(DATA/'bulk_sources.csv',index=False)
    dump('inputs/bulk_urls.json',urls)

def lineage(d):
    # Identical masks to .gfa_work/replication_input/forest.py with 3 + 1 systems and seven references removed.
    blocked={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
    exclude={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348',
             '10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
    b=d[d.source.eq('D06')].copy()
    assert sha(P/'D06.parquet')=='cd9a1341dfe5720259852ed44bbbc9bc7c4883eaef270a9ab76550ae2f0e597e'
    keep=b[~b.reference.str.lower().isin(exclude) & ~b.system_bulk.isin(blocked)]
    strict=keep[~keep.system_bulk.apply(lambda x:any(set(t.split('-'))<=set(x.split('-')) for t in blocked))]
    assert (len(keep),keep.composition.nunique(),strict.composition.nunique())==(845,825,686)
    a=d[(d.track=='rod')&(d.exclusion_reason=='')][['source','source_row','formula','system_bulk','composition','low','high','originating_doi']].copy()
    a['historical_system']=a.system_bulk.isin(keep.system_bulk)
    a['historical_doi']=a.originating_doi.isin(keep.reference)
    a['historical_composition']=a.composition.isin(keep.composition)
    a['historical_strict_composition']=a.composition.isin(strict.composition)
    for k in ['source_row','reference','low']:
        a['historical_'+k]=a.composition.map(keep.groupby('composition')[k].agg('|'.join))
    a.to_csv(DATA/'bulk_previous_training.csv',index=False)
    xt=d[d.source.isin(['D06','M07','D20','D07','D08','D12B','D12W'])& d.low.ne('') & d.composition.ne('{}')]
    matches=a.merge(xt[['source','source_row','formula','composition','low','reference','exclusion_reason']],on='composition',suffixes=('_original','_other'))
    matches['consistent']=matches.apply(lambda x:float(x.low_original)<=float(x.low_other)<float(x.high) if x.low_original!=x.high else float(x.low_original)==float(x.low_other),axis=1)
    matches.to_csv(DATA/'bulk_reconciliation.csv',index=False)
    titles={}
    for path in P.glob('D06_cr*.json'):
        meta=read(path)['message']
        titles[meta['DOI'].lower()]=html.unescape(html.unescape(meta['title'][0]))
    comp={'10.1016/j.commatsci.2016.02.037','10.1016/j.intermet.2006.10.017','10.1016/j.jallcom.2008.07.087','10.1016/j.msea.2006.06.053'}
    original={'10.1016/j.actamat.2006.02.044':'checked_table_1','10.1016/j.matlet.2004.09.049':'bounds_only',
              '10.4028/www.scientific.net/msf.475-479.3415':'cone_only'}
    out=[]
    for doi,sub in b[b.system_bulk.str.count('-').eq(2)].groupby('reference'):
        k=doi.lower()
        out.append(dict(doi=doi,rows=len(sub),systems='|'.join(sorted(set(sub.system_bulk))),title=titles.get(k,''),
                        status=original.get(k,'reversed_systems_in_MDF' if k in DOI_SWAP else 'secondary' if k in comp else 'metadata_only' if k in titles else 'not_resolved'),
                        corrected_candidate=DOI_SWAP.get(k,'')))
    pd.DataFrame(out).to_csv(DATA/'bulk_D06_doi.csv',index=False)

def articles():
    df=pd.read_csv('inputs/bulk_primary.tsv',sep='\t',dtype=str,keep_default_na=False)
    articles={'Zhang06':(8,[2,3,4],'Nominal at.%, copper suction casting, XRD, critical fully glassy rod threshold in §3.1. Ce–Al–Co and Ce–Al–Ni are lower bounds on p.3028.'),
              'Jiao12':(4,[1,2],'Copper mold, cylindrical samples, XRD. Table 1 only. Fig. 2a–d digitized independently twice for sensitivity. Body and markers disagree.'),
              'Zhang04':(4,[1,2,3],'Copper mold rods only for bulk; critical sample thickness tc. Figs. 6 and 7 resolve invalid composition in row 3 of Table 1, separately.'),
              'Wei05':(3,[1,2,3],'Rod success at 3 mm in Ar and in air, Fig. 1 and Table 1. No larger diameter failure stated.'),
              'Park05':(4,[1,2,3],'Cone, XRD and DSC. 15 mm is the largest diameter of the mold and a lower bound. Excluded from rods.')}
    blocks=[];md=[];manifest=[]
    for src,g in df.groupby('source'):
        pages,checked,note=articles[src]
        f=P/g.file.iloc[0]
        manifest.append(dict(source=src,raw=f.as_posix(),sha256=sha(f),doi=g.doi.iloc[0],method='builtin_vlm',
                     reason='local research only; no upload to external PDF service',page_count=pages,scope='targeted ternary rows and method',
                     pages_requested=checked,pages_visually_checked=checked,other_pages='out of scope',
                     schema='bulk_pdf_blocks.jsonl, fields source, block, page, page_print, formula, Dmm, Tg, Tx, Tl, temperature_unit',check=note))
        md.extend([f'## {src} · {g.doi.iloc[0]}',note,'','Location | Composition | D (mm) | Tg | Tx | Tl | Temperature','---|---|---|---|---|---|---'])
        for r in g.itertuples():
            p=3 if src in ('Zhang04','Park05') else 2
            blocks.append(dict(source=src,block=r.location,page=p,page_print=r.page,formula=r.formula,Dmm=r.Dmm,Tg=r.Tg,Tx=r.Tx,Tl=r.Tl,temperature_unit=r.temperature_unit))
            md.append(' | '.join([r.location,r.formula,r.Dmm,r.Tg,r.Tx,r.Tl,r.temperature_unit]))
        md.append('')
    dump(DATA/'bulk_pdf_manifest.json',manifest)
    (DATA/'bulk_pdf_blocks.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in blocks),encoding='utf8')
    (DATA/'bulk_pdf.md').write_text('\n'.join(md),encoding='utf8')

if __name__=='__main__':
    frame=validate()
    sources(frame)
    lineage(frame)
    articles()
    print('Verified',len(frame),'rows. No ranking or scores used.')

