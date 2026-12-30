"""Scope of additional structural tests prompted by the W13 primary-source audit."""
from round9.w13.design import *
def check(record=False):
    p=D/'additional.json';h=p.with_suffix('.sha256');A=D/'maps'
    if record:
        assert not p.exists()and not h.exists()
        fl=[A/n for n in ['CoWB_2.png','CoWB2_1.png','1510898.cif','1511587.cif','Has_c.json','Jed_c.json','CoW05.pdf','epsilon.pdf']]+[D/'additional.py',D/'protocol.json',D/'phase_models.json',U/'B-Co-W_fixed.csv']
        write(p,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        note='Retrospective expansion based on W13 literature. R8 and single-coordinate ranks already inspected. No replacements in the strict list.',
        changes=['Hold W3CoB6 as map reading, omit it, or substitute the reported W3CoB3 structure (no joint count).','Co-W measured 1273 K endpoints Co90.9W9.1 and Co77.5W22.5 replacing WCo3, pure Co mandatory.','W2B5 nominal or W2B3.58, W2B3.60, W2B3.62 by structural sensitivity only. Not an interpretation as homogeneity limits.'],
        design='All 3 x 2 x 4 combinations in core with no mixing of original and substitute entries. Keep f=.15, hold input centres. Use circle intersections in the q metric for envelope of any additions retaining mandatory phase subset. Consider pure vertices only, binaries, core, extended, core without W3CoB6, core replacing it, and core without WB. Mathematical stress, no fitting to scores.',
        sha256={i.as_posix():sha(i)for i in fl}))
        h.write_text(sha(p),encoding='ascii')
    assert h.read_text()==sha(p)
    for k,v in js(p)['sha256'].items():assert sha(k)==v
if __name__=='__main__':check('--register'in sys.argv)
