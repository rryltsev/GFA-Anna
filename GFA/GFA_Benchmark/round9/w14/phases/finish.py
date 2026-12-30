"""Audit local sources and consolidate evidence on nominal Al17Ho2."""
from coverage import *

def sources():
    sources=[]
    for fn,url in json.loads((D/'resources.json').read_bytes()):
        assert Path(fn).name==fn and url.startswith('https://')
        p=D/fn
        if p.is_file():
            assert p.stat().st_size
            if fn.endswith('.json'):json.loads(p.read_bytes())
            sources.append([fn,url,'file',p.stat().st_size,hash_file(p)])
        else:sources.append([fn,url,'not_retrieved','',''])
    save('sources.csv','name source access bytes sha256',sources)
    print('Source requests',len(sources),'unavailable',[x[0] for x in sources if not x[3]])
def ho():
    series=[]
    for key,edge,by,t,unit,sign,check in [
      ('Ho_Al','Al-Ho','Andrecut et al. 1993','','','structure','4.8%forHo2Al17'),
      ('Hua','Al-Ho-Ti','Huang et al. 2000',773,'K','reported_present','Al17Ho2,Al3Ho'),
      ('Pang','Al-Ho-Zr','Pang et al. 2010',773,'K','reported_absent','Al17Ho2wasnotfoundat773K'),
      ('HoV','Al-Ho-V','Zhan et al. 2012',773,'K','reported_absent','Al17Ho2,andAlHo2reportedintheliteraturewerenotfound'),
      ('PangCr','Al-Cr-Ho','Pang et al. 2013',500,'C','reported_absent','andAl17Ho2werenotfoundat500')]:
        fn=key+'_o.json'
        m=json.loads((D/(key+'_c.json')).read_bytes())['message']
        doi=m['DOI']
        data=json.loads((D/fn).read_bytes())
        abstract=data['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']['description']['$']
        assert check in re.sub(r'\s','',abstract)
        assert doi.lower() in (D/fn).read_text('utf-8').lower()
        series.append(['Al-Co-Ho','Al-Ho','Ho2Al17',edge,by,t,unit,sign,0,doi,'https://doi.org/'+doi,'abstract, pp. '+m['page'],fn,hash_file(D/fn)])
    save('ho_checks.csv','target edge formula source_system authors T unit status target_equilibrium doi source locator asset sha256',series)
    print('Al17Ho2:',Counter(x[7] for x in series))
def audit():
    a=rows(D/'coverage.csv');b=rows(D/'evidence.csv')
    assert len(a)==9 and len({x['system'] for x in a})==9
    assert [r['system'] for r in a if r['admitted_h15']=='1']==['B-Co-W']
    assert set(x['key'] for x in b)==set(t for r in a for t in r['other_evidence'].split('|')+[r['evidence_id']])
    for f in b+rows(D/'ho_checks.csv')+rows(D/'archive.csv'):
        assert f['source'].startswith('https://') and hash_file(D/f['asset'])==f['sha256']
    assert sum(int(x['n']) for x in a)==len(rows(D/'footprint.csv'))==120
    assert sum(int(x['pairs']) for x in a)==641
    print('Coverage and evidence OK',len(a),len(b))
    manifest=sorted(f for f in D.iterdir() if f.is_file() and f.name!='manifest.csv')
    save('manifest.csv','file bytes sha256',[[p.name,p.stat().st_size,hash_file(p)] for p in manifest])
    print('Manifest',len(manifest))
if __name__=='__main__':
    sources()
    ho()
    audit()
