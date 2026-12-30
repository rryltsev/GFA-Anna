"""Extra source freeze after retrieval, before calculation of new Co-Nb-Ni scenarios."""
from round9.w11.plan import *
def extra():
    prereg()
    p=D/'extra.json';h=D/'extra.sha256'
    if '--extra'in sys.argv:
        assert not p.exists()and not h.exists()
        files=[D/'extra.py',D/'plan.sha256',D/'sr.py',D/'ranges.py',A/'Ir_950.csv',d/'IdaThesis.pdf',d/'orchSys.html',d/'cn_zhou.json',d/'cnref0.json',d/'cnref1.json',d/'ca05.pdf',d/'sr26ref.json',d/'sr23ref.json',d/'sr26gr5_lrg.jpg',d/'sr23gr1_lrg.jpg',*d.glob('orc_*.json'),*d.glob('cn*.jpg')]
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),tasks=[
            'Co-Nb-Ni: conditional geometry for the five compositions in CN1982495A (single specimen diameter only), test all phase sets by mass balance, with and without the nearest individual phases found in ORCHID-Values. Keep temperatures separate, measure change in H15 centre and identify any strictly robust pairs. No targets, C or Hit.',
            'Audit OC records against exact sums, tie-line compatibility, possible duplicates and available original source tables. Keep T from the secondary source unless verified. Digitize no new solid edges if no temperature or duplicate reading. Check ORCHID coverage of other candidates.',
            'Ir-Ni-Ta: 950 C nominal subset from handbook as a separate plausibility test, do not complete it with points from a different T.'],
            sha256={a.as_posix():sha(a)for a in sorted(set(files))}))
        h.write_text(sha(p),encoding='ascii')
    assert h.read_text()==sha(p)
    for p,h in js(p)['sha256'].items():assert sha(p)==h,p
if __name__=='__main__':extra()
