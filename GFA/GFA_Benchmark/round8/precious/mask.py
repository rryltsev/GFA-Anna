from pathlib import Path as P
import json,csv,itertools
r=P('../..')
def get(name):
 return json.loads((r/name).read_text(encoding='utf8'))
d=get('round7/design.json')
blocked=set(d['excluded'])|set(d['primary'])
data=csv.DictReader((r/'data/bulk.csv').open(encoding='utf-8-sig'))
systems={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
exclude={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348','10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
b=[k for k in data if k['source']=='D06' and k['reference'].lower() not in exclude and k['system_bulk'] not in systems]
assert len(b)==845
strict={'-'.join(u) for row in b for u in itertools.combinations(sorted(json.loads(row['composition'])),3)}
print(len(blocked),len(strict),len(blocked|strict))
if __name__=='__main__':
 P('blocked.json').write_text(json.dumps(sorted(blocked|strict),indent=1))
 P('supersets.json').write_text(json.dumps(sorted(strict),indent=1))
 print('strict only',sorted(strict-blocked))
 print('registration missing',set(get('registration.json')['excluded'])-blocked)
 print('landolt missing',set(get('registration.json')['landolt_previously_screened'])-blocked)
