"""Register masks using only historical system identifiers. Never replace a registration."""
from pathlib import Path
import re,json,hashlib,datetime,csv
def key(x):return '-'.join(sorted(re.findall('[A-Z][a-z]?',x)))
P=Path
C=json.loads(P('protocol.json').read_text())
old=set(key(s) for k in ['development','previously_inspected','pilot_exclude','literature_case'] for s in C[k])
previous=[P('../.ext/study/protocol.json'),P('../.gfa_work/prepare.py'),P('../.localseries/screen.csv'),P('../.negative_control/check_ren.py')]
old.update(key(''.join(s)) for s in json.loads(previous[0].read_text(encoding='utf-8-sig'))['systems'].values())
old.add(key('MgCuGd'))
screen={key(row['system']) for row in csv.DictReader(previous[2].open(encoding='utf-8-sig'))}
h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
reg=dict(date=datetime.datetime.now(datetime.timezone.utc).isoformat(),protocol=C,version='1.0',excluded=sorted(old),
 landolt_previously_screened=sorted(screen), retrospective_maps=sorted(key(x) for x in C['predictions_without_scored_labels']),
 masks='Main rod excludes excluded. Report secondary strict subset also excluding all screen. All D01/03/D06 retrospective, D01 report both subsets. Raw pilot 73 training overlaps flag. Only validated primary protocol rods are primary. No joint pooling of proxy sources.',
 selection='No tuning. Positive ternary simplex integer and half at.%, lexicographic ties. Suppress <5,0,10 TV. K measured ties hypergeometric. Examples ordered by delta C then system. Absent phases -> no external W10. P02 matminer verified pairs plus originals.',
 comparisons=['W-negP','W-A0','H-W','W10-W','W-RF','RF_PW-RF_P','W-negMax','W-entropy','W-fixed','W-delta','W-Wa','W-equi','W-F','W-negHR','W-RF_frac','W-Ridge/logit','W-ET','W-HGB','W-Xie','W-random','H-Hneg','W-Wcompat','RF_PW-RF_PH','RF_PWH-RF_PW','RF_PW-RF_Pfixed','RF_PW-RF_Prandom'],
 design='per plan sections 4–7. Additional comparisons descriptive. Matbench validation separate. 3 fixed grouped 5-fold repeats on large sets, LOSO for small. No using hidden labels in splits or feature choice. No extrapolation across targets. RF500; classifier threshold >0.5. Equal system weights. Fixed seed 20261228 for additional diagnostics. 200 permutations over complete block. No exclusions based on results.',
 sources={str(p):h(p) for p in previous+list(map(P,['protocol.json','inputs/sources.tsv','inputs/pilot_properties.json','GFA_Benchmark_Codex.md','preregister.py']))})
for f,x in [('registration.json',reg)]:
 with P(f).open('x',encoding='utf8') as out:json.dump(x,out,indent=2,ensure_ascii=False)
 with P(f+'.sha256').open('x') as out:out.write(h(P(f))+'  '+f+'\n')
 print(h(P(f)),len(old),len(screen),sorted(old))
