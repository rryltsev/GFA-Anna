"""Validate a new panel, run LIT01..04 and assemble the result. Run from GFA_Benchmark."""
from pathlib import Path
import argparse,json,re,subprocess,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from assemble import assemble,require

def layout(lit,snapshot,tag):
    require(all(isinstance(t,str) and re.fullmatch('[A-Za-z0-9_-]+',t) for t in (snapshot,tag)),'snapshot or id')
    require(snapshot.upper() not in ('R9','R7_FIXTURE_NOT_EVIDENCE'),'protected snapshot')
    home=lit/'runs'/snapshot
    return [home/(tag+k) for k in ('_a','_b','_c','')],home/(tag+'_union')

def run(config,lit,tag,checked):
    if not __debug__:raise RuntimeError('Enable assertions')
    lit=lit.resolve()
    config=config.resolve()
    checked=checked.resolve()
    snapshot=json.loads(config.read_text(encoding='utf-8-sig'))['snapshot']
    paths,out=layout(lit,snapshot,tag)
    for p in [*paths,out,checked]:
        require(not p.exists() and not p.is_symlink(),('already exists',p.name))
    require(not any(checked.is_relative_to(p) for p in [*paths,out]),'keep checked config outside run directories')
    guard=HERE.parent/'extension/guard.py'
    require(guard.is_file(),'missing extension/guard.py')
    subprocess.run([sys.executable,'-B',guard,'--config',config,'--out',checked,
                    '--lit',lit,'--expand',tag],cwd=lit.parent,check=True)
    require(json.loads(checked.read_text(encoding='utf8'))['snapshot']==snapshot,'changed snapshot')
    return assemble(paths,out),out
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--config',type=Path,required=True)
    ap.add_argument('--checked',type=Path,required=True)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--id',dest='tag',required=True)
    report,out=run(**vars(ap.parse_args()))
    print(json.dumps(report))
    print('Verified union',out)
