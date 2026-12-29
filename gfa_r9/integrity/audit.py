"""Verify the public R9 package and optionally its four local, sealed inputs."""
from pathlib import Path, PurePosixPath
from collections import Counter
from urllib.parse import unquote
import argparse
import json
import posixpath
import re
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'release'))
from assemble import STAGES, KEYS, digest, index, parse, require, sealed

def canonical(path):
    b=path.read_bytes()
    return b if path.suffix in {'.docx','.xlsx','.png'} else b.replace(b'\r\n',b'\n')

def inventory(root):
    listing='integrity/files.sha256'
    names=set()
    sizes=0
    for line in (root/listing).read_text('utf-8').splitlines():
        sha,name=line.split('  ',1)
        rel=PurePosixPath(name)
        require(name==rel.as_posix() and not rel.is_absolute() and '..' not in rel.parts
                and '\\' not in name and ':' not in name and name not in names and name!=listing,('path',name))
        f=root/name
        require(f.resolve().is_relative_to(root) and f.is_file() and not f.is_symlink(),('missing',name))
        b=canonical(f)
        require(digest(b)==sha,('checksum',name))
        names.add(name)
        sizes+=len(b)
    require({'integrity/audit.py','integrity/seals.csv','README.md','check_all.py'}<=names,'incomplete manifest')
    names.add(listing)
    require(len({x.casefold() for x in names})==len(names),'path collision')
    dirs={str(p) for n in names for p in PurePosixPath(n).parents}
    links=0
    docs=sorted(n for n in names if n.endswith('.md'))
    for name in docs:
        text=(root/name).read_text(encoding='utf-8-sig')
        for link in re.findall(r'\[[^\]]*\]\((?!https?://)([^)]*)\)',text):
            target,_,anchor=unquote(link).partition('#')
            dst=posixpath.normpath(posixpath.join(posixpath.dirname(name),target)) if target else name
            require(dst in names or dst in dirs,('link',name,link))
            if anchor:
                require(dst.endswith('.md'),('anchor target',dst))
                titles=re.findall(r'^#+\s+(.+)$',(root/dst).read_text(encoding='utf-8-sig'),re.M)
                slugs={re.sub(r'[^\w -]','',v.strip().lower()).replace(' ','-') for v in titles}
                require(anchor in slugs,('anchor',name,link))
            links+=1
    print('Package:',len(names)-1,'checksums,',sizes,'canonical bytes,',len(docs),'Markdown files,',links,'internal links')

def anchors(data):
    rows=index([r for r in parse(data) if r['model_id'] in {'H','H15'}],KEYS['predictions'])
    counts=Counter((r['model_id'],r['variant'],r['status']) for r in rows.values())
    require(counts=={('H','strict','ok'):120,('H','blocked','ok'):120,
                     ('H15','strict','ok'):17,('H15','strict','missing'):103},counts)
    require({r['system'] for r in rows.values() if r['model_id']=='H15' and r['score']}=={'B-Co-W'},'H15 panel')
    return rows

def signature(rows):
    return digest(json.dumps([rows[k] for k in sorted(rows)],ensure_ascii=False,sort_keys=True,
                             separators=(',',':')).encode('utf-8'))

def local_record(folder,inputs,expected):
    data,sha,count=sealed(folder)
    stage=folder.name
    for table in KEYS:
        b=data[table+'.csv']
        require(digest(b)==inputs[stage,table]['input_sha256'],(stage,table))
    h=anchors(data['predictions.csv'])
    require(h==expected,(stage,'H/H15 drift'))
    manifest=(folder/'manifest.sha256').read_bytes()
    require(digest(manifest)==sha,stage)
    splits=sorted(v for v in manifest.decode('utf-8-sig').splitlines() if v.split('  ',1)[1].startswith('splits/'))
    names={v.split('  ',1)[1] for v in splits}
    require(names=={'splits/'+s+'.csv' for s in {r['system'] for r in h.values()}|{'blocked','extended_ids'}},stage)
    return dict(stage=stage,files=str(count),manifest_sha256=sha,labels_sha256=digest(data['labels.csv']),
                split_files=str(len(splits)),splits_sha256=digest(('\n'.join(splits)+'\n').encode('utf-8')),
                H_H15_rows=str(len(h)),H_H15_sha256=signature(h))

def controls(root,runs):
    expected=anchors((root/'all_rounds/predictions.csv').read_bytes())
    require(expected==anchors((root/'results/predictions.csv').read_bytes()),'published H/H15 drift')
    records=parse((root/'integrity/seals.csv').read_bytes())
    inputs=index(parse((root/'all_rounds/inputs.csv').read_bytes()),'stage table')
    require([r['stage'] for r in records]==list(STAGES) and len(inputs)==20,'stages')
    require([int(r['files']) for r in records]==[281,462,492,290],'sealed file counts')
    for k in ['labels_sha256','splits_sha256','H_H15_sha256']:
        require(len({r[k] for r in records})==1,k)
    for r in records:
        stage=r['stage']
        require(r['H_H15_rows']=='360' and r['H_H15_sha256']==signature(expected),stage)
        require(r['split_files']=='11' and r['labels_sha256']==inputs[stage,'labels']['input_sha256'],stage)
        if runs:
            require(r==local_record((runs/stage).resolve(),inputs,expected),('local seal',stage))
    print('Public H/H15: 360 matching records including 103 explicit omissions.')
    if runs:
        print('Local LIT01-04 verified: 1525 files, 20 table hashes, identical labels, 11 split files and 360 H/H15 records per stage.')
    else:
        print('Local original files not requested. Use --runs for that additional check.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--runs',type=Path,help='optional local R9 directory containing lit01 through lit04')
    args=ap.parse_args()
    inventory(ROOT)
    controls(ROOT,args.runs)
