"""Compatibility fix for the hull call; original calculation and registration are preserved."""
from round9.w05 import ho
from gfa_bench.phys_phases import _hull_calc
from datetime import datetime,timezone
import sys
def hull(m):
    m['elements']=ho.S.split('-')
    return _hull_calc(m)
def check():
    adapt=ho.D/'adapter.json'
    if '--record' in sys.argv:
        assert not adapt.exists()
        ho.write(adapt,dict(utc=datetime.now(timezone.utc).isoformat(),sha256=ho.sha(__file__),protocol=ho.sha(ho.D/'ho_protocol.json'),fix='First call failed with KeyError elements before the first prediction. Provide element names to the hull routine for canonical sorting.'))
    assert ho.js(adapt)['sha256']==ho.sha(__file__)and ho.js(adapt)['protocol']==ho.sha(ho.D/'ho_protocol.json')
    ho._hull_calc=hull
    ho.run('--record'in sys.argv)
if __name__=='__main__':check()
