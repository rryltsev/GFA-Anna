from frames import *
import subprocess,platform,re,importlib.metadata
def git(repo,*args):
    return subprocess.check_output(['git','-c','safe.directory='+repo.as_posix(),'-C',str(repo),*args],encoding='utf8').strip()
local=OUT.parents[3]
control=S.parent
ref=git(control,'rev-parse','HEAD')
assert ref=='7b7b795f490b36046ffc9e47174520f0f609ac63'
orig='c4db1b385512844f5a85bf4977fccf953254bb9b'
files=set()
def add(p):files.add(p)
def include(root,*globs):
    for pattern in globs:
        files.update(p for p in root.glob(pattern) if p.is_file())
include(M,'*.json','checkpoints/*.json','md/*.py','loader/*.py','relax/*.py','collect_data/*.py','*.py','run_md.sh','logs/relax.log','logs/md.log','logs/slurm_out/md_*','relax_structure/**/*','stucture/md_triple/**/*')
include(W,'D_assets/*.zip','replay/**/*.csv','MIAR_snapshot.csv','results_analysis/detailed_results.json','sacct*.txt','remote.txt','jobsC.txt','env.txt','weightsB.txt','test_probe.txt','status.txt','code*/inventory.csv','code*/scan.json','index/scan.json','index/errors.csv','index/inventory.csv','ase328/ase/atoms.py','ase328/ase/md/melchionna.py')
include(W/'thermo_benchmark','**/*.py','logs/*GRACE*','results_analysis.tar.gz','**/configs/enthalpy_benchmark_pipe.json','**/structures/**/*','**/results_benchmark/GRACE/**/*')
include(ROOT/'umt','common_md.py','pilot.py','qc/thermo_stats.py','al1565/qc/phase_check.py','al1565/series56/series.submission.json')
for f in paths():
    if f.suffix=='.npz':include(f.parent,'*.json','initial.npz','thermo.csv','frames.npz')
include(control,'manuscript/Maiorova_chapter_1.docx')
include(S,'CALPHAD/stage1/input/md.csv','FM/MD_210/tables/old_GRACE_214.csv','chapter1/audit/ChapterComparison/input/*.csv','chapter1/audit/ChapterComparison/results/archive427.csv')
include(C,'**/*.csv','**/*.gz','**/*.json','**/*.py')
include(F,'*.py','r11*/**/*.csv','r04/*.csv','r10/binary94.csv','production/r10/**/*.json','production/r10/**/thermo.csv')
include(F/'local_md','worker.py','quality.py')
include(OUT.parent/'production/r10','**/*.json','**/thermo.csv')
include(OUT,'targets*.csv','*.py','tests/*.py')
check={}
for row in read(W/'code/inventory.csv'):
    if row['sha256']:check[M/row['relative_path']]=row['sha256']
for row in read(W/'codeB/inventory.csv'):
    if row['sha256']:check[W/'thermo_benchmark'/row['relative_path']]=row['sha256']
digests=[]
for file in sorted(files):
    digest=sha(file)
    if file in check:assert digest==check[file],file
    digests.append(dict(file=file.relative_to(ROOT).as_posix(),bytes=file.stat().st_size,sha256=digest))
save('hashes',digests)
versions=git(control,'diff','--name-status',orig,ref)
(OUT/'versions.md').write_text('# Версии и границы проверки\n\nИсходная рабочая копия GFA-Anna на момент начала аудита — '+orig+'. В ней отсутствовал контрольный коммит. Он получен в отдельную копию grace_work/snapshot. Проверены r11a и r11b. Состояние рабочей копии до аудита сохранено в grace_work/status.txt. Разница коммитов касается r11b и текущих результатов локальной серии. Для МИАР использована отдельная локальная таблица predictions_wide.csv с SHA-256 в hashes.csv. Исходная глава найдена в корневом manuscript.\n\n## Изменения от локального коммита до '+ref+'\n\n```text\n'+versions+'\n```\n\n## Изменения до начала аудита\n\n```text\n'+'Локальные изменения зафиксированы до аудита. Подробности в приватном файле grace_work/status.txt.'+'\n```\n',encoding='utf8')
weights={}
for file in ['remote.txt','weightsB.txt']:
    for line in (W/file).read_text(encoding='utf8').splitlines():
        m=re.search(r'([a-f0-9]{64})  (\S+)$',line)
        if m and 'GRACE-2L-OMAT-large-ft-AM/' in m[2]:weights[re.sub(r'^.*/md_project/model/', 'MODEL_A/', m[2])]=m[1]
weights['C/kokkos.npz']=load(C/'protocol.json')['model_sha256']
manifest=dict(snapshot=ref,original=orig,current_at_manifest=git(local,'rev-parse','HEAD'),archive_root='ARCHIVE',remote_inventory='PRIVATE_INDEX',archive_commit_candidate='ecb3e7427103b914e1ff3fe45f63f9b8254042e5',
    caution='No run-time weight hash for A or B. Configuration copies omit credentials. Temp archives and code search outside the identified families are excluded.',
    weights=weights,archive_config_original={p.name:load(p)['original_sha256'] for p in M.glob('miedema_config*.json')},
    python=platform.python_version(),packages={p:importlib.metadata.version(p) for p in ['ase','numpy','scipy','pandas','matplotlib','python-docx','spglib']},input_index='hashes.csv',input_count=len(files),index_sha=sha(OUT/'hashes.csv'),scan={s:{**load(W/s/'scan.json'),'root':path} for s,path in zip(['index','code','codeB'],['ARCHIVE','ARCHIVE/miedema_pipline','ARCHIVE/thermo_benchmark'])},checkpoint_A=len(read(OUT/'targets_A.csv')),target_B=len(read(OUT/'targets_B.csv')),outputs={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file() and p.suffix in ['.csv','.md','.png','.py','.txt']})
(OUT/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print(len(files),'inputs')
