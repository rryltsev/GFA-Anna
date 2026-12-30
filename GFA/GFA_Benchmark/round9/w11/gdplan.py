"""Explicitly retrospective: sign and tie suspected from the two centres and compositions."""
from round9.w11.mapplan import *
def gdplan():
    mapplan()
    p=D/'gdplan.json';h=D/'gdplan.sha256'
    if '--gd'in sys.argv:
        assert not p.exists()and not h.exists()
        files=[D/'gdplan.py',D/'mapplan.sha256',A/'Gd773.csv',A/'Gd773_options.csv',D/'lanthanides/gd.csv',R/'Резерв.csv']
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),analysis='All three previously known Al-Fe-Gd compositions (2/1/1 mm) of round8. No aggregate metric, no extension of strict cohort. Verify nearest-centre and rank invariance for all possible maps by balance only and evaluate the 773 K hypotheses separately for sensitivity. No adjustment for labels.',sha256={a.as_posix():sha(a)for a in sorted(set(files))}))
        h.write_text(sha(p),encoding='ascii')
    assert h.read_text()==sha(p)
    for p,h in js(p)['sha256'].items():assert sha(p)==h,p
if __name__=='__main__':gdplan()
