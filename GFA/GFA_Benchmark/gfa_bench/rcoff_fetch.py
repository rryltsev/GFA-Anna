"""Public research datasets and archived OOF. No remotely supplied code is run."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from datetime import datetime, timezone
from urllib.request import Request, urlopen
from hashlib import sha256
import json, sys

BASE=Path(__file__).resolve().parents[1]
RAW=BASE/'raw'/'rcoff'
GH='https://raw.githubusercontent.com/materialsproject/matbench/'
HF='https://huggingface.co/'
FIG='https://api.figshare.com/v2/articles/'
initial={
 'D02.json.gz':'https://ml.materialsproject.org/projects/matbench_glass.json.gz',
 'D02.git.json':'https://api.github.com/repos/materialsproject/matbench/git/trees/main?recursive=1',
 'D02.split.json.gz':GH+'main/matbench/matbench_v0.1_validation.json.gz',
 'D02.license.txt':GH+'main/LICENSE',
 'D12.fig.json':FIG+'15160197',
 'D13.hf.json':HF+'api/datasets/foundry-ml/dataset_metallicglass_rc',
 'D14.hf.json':HF+'api/datasets/foundry-ml/dataset_metallicglass_rc_llm',
 'D14.fig.json':FIG+'22213747',
 'D15.fig.json':FIG+'26142382',
 'D15.first.bin':('https://ndownloader.figshare.com/files/47720605',(0,65535)),
 'D15.pdf':'https://arxiv.org/pdf/2606.21467',
 'M04.hf.json':HF+'api/models/Rtx09x/TRIADS',
 'M04.code.txt':HF+'Rtx09x/TRIADS/raw/b90bf213d9bc922b14041cf997bf323b1c4d05c8/model_code/classification_model.py',
 'M04.app.txt':HF+'Rtx09x/TRIADS/raw/main/app.py',
 'M04.readme.txt':HF+'Rtx09x/TRIADS/raw/main/README.md',
}

def fetch(entry):
    name,url=entry
    byte_range=None
    if isinstance(url,tuple):
        url,byte_range=url
    dest=RAW/name
    meta=RAW/(name+'.meta.json')
    if dest.exists() and meta.exists():
        assert sha256(dest.read_bytes()).hexdigest()==json.loads(meta.read_text())['sha256']
        return
    headers={'User-Agent':'GFA-Benchmark/1.0 scientific data audit'}
    if byte_range: headers['Range']='bytes=%d-%d'%byte_range
    log=dict(utc=datetime.now(timezone.utc).isoformat(),url=url,name=name,range=byte_range)
    try:
        with urlopen(Request(url,headers=headers),timeout=50) as r:
            log.update(http=r.status,final_url=r.url.split('?')[0],etag=r.headers.get('etag'),
                       content_range=r.headers.get('content-range'))
            if byte_range and not str(log['content_range']).startswith(f'bytes {byte_range[0]}-'):
                raise ValueError('Server did not confirm requested range')
            if int(r.headers.get('Content-Length',0))>120_000_000: raise ValueError('>120 MB')
            body=r.read(120_000_001)
            if len(body)>120_000_000:raise ValueError('>120 MB')
            if name.endswith('.json'):json.loads(body)
            if name.endswith('.pdf') and not body.startswith(b'%PDF-'):raise ValueError('Non-PDF response')
            if name.endswith('.gz'):assert body.startswith(b'\x1f\x8b')
            if name.endswith('.parquet'):assert body[:4]==body[-4:]==b'PAR1'
            log.update(sha256=sha256(body).hexdigest(),size=len(body))
            dest.write_bytes(body)
            print(name,len(body),flush=True)
    except Exception as exc:
        log.update(error=str(exc).split('?')[0][:300])
        print(name,log['error'],flush=True)
    meta.write_text(json.dumps(log,indent=2))

def batch(entries):
    RAW.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(fetch,entries.items()))

def pinned():
    rev='102cff4f2765abf6222348b98e65f65957b6e77e/'
    items={
     'D02.split.json':GH+rev+'matbench/matbench_v0.1_validation.json',
     'D02.task.txt':GH+rev+'matbench/task.py',
     'D02.data.txt':GH+rev+'matbench/data_ops.py',
     'M02.json.gz':GH+rev+'benchmarks/matbench_v0.1_modnet_v0.1.12/results.json.gz',
     'M03.json.gz':GH+rev+'benchmarks/matbench_v0.1_automatminer_expressv2020/results.json.gz',
     'D12.zip':'https://ndownloader.figshare.com/files/29125236',
     'D14.xlsx':'https://ndownloader.figshare.com/files/43435875',
     'D15.head.bin':('https://ndownloader.figshare.com/files/47720605',(0,8388607)),
     'M04.weights.txt':HF+'Rtx09x/TRIADS/raw/0b51ed562312c37b3fadcbf790496b277d350e42/weights/README.md',
    }
    for source,suffix,release in [('D13','','6febbeed4d39cb8f63b5870e341c5b223a73c880'),
                                  ('D14','_llm','3607f3f5ece06473226372cd8460c2d2061b3f2b')]:
        base=HF+'datasets/foundry-ml/dataset_metallicglass_rc'+suffix+'/resolve/'+release+'/'
        items[source+'.parquet']=base+'data/train-00000-of-00001.parquet'
        items[source+'.readme.txt']=base+'README.md'
    tar='https://ndownloader.figshare.com/files/47720605'
    for pos in [470,600]:
        items[f'D15.sample{pos}.bin']=(tar,(pos*2**20,(pos+1)*2**20-1))
    model=HF+'Rtx09x/TRIADS/'
    commit='0b51ed562312c37b3fadcbf790496b277d350e42/'
    aws='https://pmc-oa-opendata.s3.amazonaws.com/PMC7887254.1/'
    items.update({'M04.glass.bin':model+'resolve/'+commit+'weights/glass/weights.pt',
       'M04.newcode.txt':model+'raw/'+commit+'model_code/classification_model.py',
       'D16.aws.pdf':aws+'PMC7887254.1.pdf','D16.aws.xml':aws+'PMC7887254.1.xml',
       'D16.aws.jpg':aws+'41598_2021_83384_Fig3_HTML.jpg',
       'D16.fig2.jpg':aws+'41598_2021_83384_Fig2_HTML.jpg',
       'D16.supp.docx':aws+'41598_2021_83384_MOESM1_ESM.docx'})
    return items

if __name__=='__main__':
    core={key:value for key,value in initial.items() if key not in ('D15.pdf','D02.split.json.gz','D15.first.bin')}
    batch(core | pinned())
