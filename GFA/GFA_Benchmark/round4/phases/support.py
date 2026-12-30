"""Checks and unresolved candidates only. Never writes prediction inputs."""
from pathlib import Path
import csv,json,hashlib,collections
D=Path(__file__).resolve().parent
B=D.parents[1]
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(file,rows):
    with (D/file).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for k,h in json.loads((D/'sha256.json').read_text(encoding='utf-8')).items():
    assert sha(D/k)==h,k
ev=[row for row in read(D/'structural.csv') if row['system']=='P-Pt']
def include(s,fs,cite,url,note):
    for f in fs.split():
        ev.append(dict(system=s,formula=f,source=cite,url=url,note=note,level='core'))
include('Ni-P','Ni3P Ni5P2 Ni8P3 Ni12P5 Ni2P Ni5P4 NiP NiP2 NiP3',
        'Investigation in the ternary Ta-Ni-P system, section on Ni-P, 2021','https://www.sciencedirect.com/science/article/pii/S0925838820344856',
        'Девять номинальных формул в авторской сводке. Составы полиморфов объединены.')
include('Ni-Pt','Ni3Pt NiPt NiPt3','Popov et al. 2022, X-ray diffraction reinvestigation of the Ni-Pt phase diagram',
        'https://doi.org/10.1016/j.jallcom.2021.161974','Составы центров упорядоченных областей. Есть расхождения в трактовке трёхфазных равновесий.')
include('Cu-P','Cu3P Cu2P7 CuP2','ORCHID / 10.1007/s11669-024-01112-z',
        'https://data.orchid-project.org/phases/pages/CU-P.html','Три номинала. Полиморфы Cu3P объединены.')
include('Cu-Pt','Cu3Pt CuPt','Assessed Cu-Pt phase diagram, LMU','https://ac2praktikum.cup.uni-muenchen.de/PDFs/Phasendiagramme/cupt-g1a.pdf',
        'Два подписанных соединения. LPS и неподписанная область с прерывистой границей не дают дополнительного подтверждённого номинала.')
write('binary_evidence.csv',ev)
assert len(ev)==19
ca=[]
for phase,mg,ag,calcium in [('P1',(52,72),(13,28),(15,17)),('P2',(29,33),(35,40),(31,32)),('P3',('',''),('',''),('','')),('P4',(12,19),(59,61),(21,27))]:
    ca.append(dict(system='Ag-Ca-Mg',temperature_C=350,phase=phase,Mg_low=mg[0],Mg_high=mg[1],Ag_low=ag[0],Ag_high=ag[1],Ca_low=calcium[0],Ca_high=calcium[1],units='at.%',source='10.1007/s11669-021-00926-5',locator='abstract',status='independent_marginal_ranges' if phase!='P3' else 'not_identified_in_accessible_text'))
write('ag_ca_mg_ranges.csv',ca)
excluded=read(B/'round3/phases/not_admitted.csv')
status={r['system']:r for r in excluded if r['origin']!='thresholds'}
for name,flag in [('structural','structural_only'),('partial','partial_section_only')]:
    for a in read(D/(name+'_allowlist.csv')):
        k=a['system']
        if not k in status:status[k]=dict(system=k,origin='round4',reason='',search_jsonl_and_1based_line='',source_id='',status='')
        r=status[k]
        if r['status']=='structural_only' and name=='partial':r['status']='structural_and_partial'
        else:r['status']=flag
        r['reason']=a['caution']
        r['source_id']=a['reference']
current={
'Be-Cu-Zr':'be, becheck',
'Ag-P-Pt':'pt, pt2, platinum, nip',
'Cu-P-Pt':'pt, pt2, platinum, nip',
'Ni-P-Pt':'pt, pt2, platinum, nip',
'Ag-Ca-Mg':'agmg, ymg, p3',
'Ag-Mg-Yb':'ybmg, mgpdyb',
'Ca-Mg-Pd':'pd, znextras, mgpdyb',
'Mg-Pd-Yb':'pd, mgpdyb',
'Cu-Mg-Yb':'ybmg, ybcu',
'Ce-Cu-Ga':'cecu, alhotest',
'Cu-Ga-Zr':'cugazr',
'Al-Co-Ho':'holmium, alhotest',
'Ag-Mg-Y':'agmg, ymg',
'B-Co-Er':'borides, alhotest',
'Mg-Yb-Zn':'ybmgzn, znextras, villars'}
status['Cu-P-Pt'].update(reason='В работе Wessely наблюдались неидентифицированные продукты кристаллизации. Бинарные номиналы установлены, равновесных тройных формул недостаточно.',source_id='Wessely 2018, §1.6.3, Table 1.2, Fig. 3.23')
status['Ni-P-Pt'].update(reason='Установлены номинальные бинарные соединения. Подтверждённой сводки самостоятельных тройных равновесных фаз нет.',source_id='10.1016/j.jallcom.2021.161974, S0925838820344856')
assert set(current)==set(status)
for k,j in current.items():
    files=j.split(', ')
    assert all((D/(f+'.jsonl')).exists() for f in files)
    status[k].pop('search_jsonl_and_1based_line')
    status[k]['query_files']='|'.join(f+'.jsonl' for f in files)
write('not_admitted.csv',list(status.values()))
print('Missing full sections:',collections.Counter(x['status'] for x in status.values()))
log=[]
for f in sorted(D.glob('*.jsonl')):
    if f.name=='download.jsonl':continue
    data=[json.loads(s) for s in f.read_text(encoding='utf-8').splitlines()]
    for n,x in enumerate(data,1):
        log.append(dict(file=f.name,line=n,query=x['q'],n_search_results=sum(1 for r in x['results'] if 'Empty search results' not in r)))
write('search_log.csv',log)
print('Queries',len(log))

