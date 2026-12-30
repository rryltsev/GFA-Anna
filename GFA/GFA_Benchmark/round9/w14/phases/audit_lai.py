"""Post-transcription match to R8 by composition, including the eight left-censored symbols."""
from read_lai import D,hash_file,save
import csv, collections, re
BASE=D.parents[2]
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def main():
    assert hash_file(D/'readings.csv')=='dcf40af475a8c27f70f54f72ef3ee060204b91fe902934ad2b5673b174d7a6da'
    assert hash_file(D/'censored.csv')=='9b06c90b616fcd47cc4c0da2418fc191959cbd6010fe0290490c488253f07801'
    orig=BASE/'round8/observations.csv'
    ref=[r for r in rows(orig) if r['system']=='B-Co-W']
    study=rows(D/'readings.csv')
    more=rows(D/'censored.csv')
    markers={r['formula']:r for r in rows(D/'calibration.csv')}
    assert len(markers)==25 and len(ref)==len(study)==17 and len(more)==8
    refs={r['formula']:r for r in ref}
    assert len(refs)==17 and {a['formula'] for a in study}==set(refs)
    assert set(refs).isdisjoint({r['formula'] for r in more})
    assert len({q['series_id'] for q in ref})==1
    results=[]
    for a in study+more:
        assert a['source'].startswith('https://') and (D/a['asset']).is_file()
        f=a['formula'];data=markers[f];m=a['Dmm'];n=data['id']
        original=refs.get(f)
        totals={k:int(y) for k,y in re.findall(r'(Co|W|B)(\d+)',f)}
        assert sum(totals.values())==100 and all(totals[k]==int(data[k]) for k in totals)
        assert m==data['Dmm']
        if original:
            assert float(m)==float(original['Dmm'])==float(original['high'])==float(original['low'])
            assert original['units']=='mm' and original['method']=='Cu_mould_rod_XRD'
            assert original['doi']=='10.1016/j.jnoncrysol.2020.120194'
            assert original['prior_location']=='F1a.'+n
            assert all(abs(100*float(original['x'+str(i+1)])-totals[k])<1.e-8 for i,k in enumerate(['B','Co','W']))
            if original['location'].startswith('Table'):
                assert 'Table 1 row '+original['location'].split()[-1] in a['locator']
            match=[original['Dmm'],original['obs_id'],original['location'],'exact_match']
        else:
            assert m=='<1.0'
            match=['','','','not_in_numeric_series']
        results.append([n,f,m,*match,data['in_methods_range'],data['check_error_pp'],a['comment']])
    save('audit_lai.csv','id formula Dmm R8_Dmm obs_id R8_locator status in_methods_range check_error_pp note',results)
    counts=collections.Counter(a['Dmm'] for a in study+more)
    assert counts=={'1.0':10,'1.5':3,'2.0':4,'<1.0':8}
    assert sum(m*n for k,m in counts.items() for l,n in counts.items() if k>l and not l.startswith('<') and not k.startswith('<'))==82
    print('R8 SHA256',hash_file(orig),'matched 17/17, counts',counts)
    for rows_ in [study,more]:
        selected=[markers[a['formula']] for a in rows_]
        print('Outside nominal range:',[r['formula'] for r in selected if r['in_methods_range']=='0'])
        print('Max check error at.%',max(float(r['check_error_pp']) for r in selected))
if __name__=='__main__':main()
