"""Reconcile overlapping D tables and identify files by hash without retaining unrelated local paths."""
from round9.w12.rescan import *
import datetime as dt
def uploads():
    dest=N/'uploads.json'
    assert not dest.exists()
    src=P.home()/'Downloads';start=dt.datetime.fromisoformat('2026-12-28T21:18:00+05:00')
    suffix=['.pdf','.docx','.xlsx','.csv','.cif','.zip','.rar','.tar']
    recent=[p for p in src.iterdir()if p.is_file()and p.suffix.lower()in suffix and p.stat().st_mtime>=start.timestamp()]
    us=[]
    for k in ['lai2019.pdf','lai2020.pdf','zhang2014.pdf','zhang2014 (1).pdf','10.1016@j.intermet.2009.04.012.pdf','dun2012.pdf']:
        x=src/k;y=P('round7/sources')/k
        assert sha(x)==sha(y)
        us.append([k,y.as_posix(),sha(x)])
    dest.write_text(json.dumps(dict(at=dt.datetime.now().astimezone().isoformat(),since=start.isoformat(),file_types=suffix,new_files=len(recent),same_as_project=us),ensure_ascii=False,indent=1),encoding='utf8')
def main(record=False):
    u=json.loads((N/'uploads.json').read_text(encoding='utf8'))
    assert u['new_files']==0 and len(u['same_as_project'])==6
    for nm,p,x in u['same_as_project']:assert sha(p)==x and P(p).name==nm
    a=rd(N/'formulas.csv')
    b=a.query("stream=='supp' and state=='outside' and positive=='1'").copy()
    assert len(b)==396 and b.key.nunique()==346 and b.prior_lead.eq('1').all()
    proxy=rd(W/'catalog/leads.csv').query("source=='R11' and possible_proxy=='True'")
    assert {key(normalize(parse(s.replace(' ',''))))for s in proxy.formula}==set(b[b.diameter=='0.1'].key)
    t=b[b.diameter!='0.1'];assert len(t)==58 and t.key.nunique()==8 and t.system.nunique()==8
    x=a.query("stream=='supp' and state=='accepted system'").copy()
    x['duplicate_group']=[key(unpack(v))for v in x.raw]
    g,_=data();x=x.merge(g[['obs_id','low','originating_doi','duplicate_group','location']],how='left',validate='many_to_one')
    assert len(x)==69 and x.obs_id.nunique()==42 and not x.low.isna().any()
    x['same_mm']=np.isclose(x.low,x.diameter.astype(float),rtol=0,atol=1.e-7)
    x['same_provenance']=np.where(x.ref=='','unspecified',np.where(x.ref.str.lower()==x.originating_doi.str.lower(),'same reference','different reference'))
    assert x[~x.same_mm].raw.value_counts().to_dict()=={'Ho55Al25Co20':8,'Ce70Ga15Cu15':5}
    save(x[['source','sheet','row','system','raw','diameter','ref','qc','obs_id','low','originating_doi','location','same_mm','same_provenance']],'secondary',record)
    records=[]
    for (src,sh),z in a[a.stream=='supp'].groupby(['source','sheet']):
        p=z.query("state=='outside' and positive=='1'")
        records.append([src,rd(U/'literature.csv').iloc[int(src)].doi,sh,len(z),sum(z.n==''),sum(z.n=='3'),sum(z.state=='excluded'),sum(z.state=='accepted system'),len(p),sum(p.diameter=='0.1'),sum(p.prior_lead!='1')])
    save(pd.DataFrame(records,columns='source doi sheet rows unresolved ternary masked old_system outside_positive proxy unseen'.split()),'sources',record)
    for i in ['g','aws']:
        for typ in ['Sheet1','T1']:
            c=a[a.sheet=='6736'+i+' '+typ]
            assert len(c)==(715 if typ=='Sheet1'else 713)
    target=rd(W/'catalog/r17_final_dataset.csv')
    records=[]
    for i in ['g','aws']:
        c=a[a.sheet=='6736'+i+' Sheet1'].reset_index(drop=True)
        assert (c.raw==target.Alloy).all()
        diff=c[c.diameter!=target.iloc[:,-1]]
        assert set(diff.row)=={'183','340'}
        for j,row in diff.iterrows():
            assert row.diameter=='0.75' and target.iloc[j,-1]=='0.8'
            records.append([row.sheet,row.row,row.raw,row.diameter,target.iloc[j,-1],row.state])
    save(pd.DataFrame(records,columns='table row formula supplement R17 state'.split()),'R17_deltas',record)
    from round9.w12.supp.mining import main as sources,check,A
    log=[json.loads(s)for s in (D/'access.jsonl').read_text(encoding='utf8').splitlines()]
    status=[]
    for i in sources+[2267]:
        pid=check(i)
        attempts=[r for r in log if r['name'].startswith(str(i)+'_mmc')]
        assert attempts and all(pid in r['url']for r in attempts)
        hits=[r['name']for r in attempts if r.get('sha256')]
        status.append([i,A[i]['doi'],A[i]['title'],pid,len(attempts),len(hits),'|'.join(hits),sum(a.source==str(i))])
    save(pd.DataFrame(status,columns='source doi title PII attempts files local extracted'.split()),'PII',record)
    # Only extractions of numerical data, never execute any resources inside the archive.
    with zipfile.ZipFile(grab(4445,'zip'))as f:assert f.read('Supplementary Materials.rar')==(D/'4445.rar').read_bytes()
    assert [len((D/nm).read_bytes())for nm in ['4445_A.xlsx','4445_B.docx']]==[178683,149369]
    print('69 secondary records, 42 compositions, two distinct label discrepancies. 338 replicated proxy keys.')
if __name__=='__main__':
    if '--uploads'in sys.argv:uploads()
    main('--record'in sys.argv)
