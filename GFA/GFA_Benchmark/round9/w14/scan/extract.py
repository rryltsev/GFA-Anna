"""Offline scan of the frozen article corpus. Restricted to pages without adequate text.
Windows OCR, en-US. The engine never receives a URL, source path or command over stdin.
Local gzipped working cache allows subsequent searches without rerunning OCR.
"""
import sys,hashlib,subprocess,pymupdf,csv,json,base64,os,time,gzip
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
D=Path('round9/w14/scan'); OLD=Path('round9/w13')
pymupdf.TOOLS.mupdf_display_errors(False)
pymupdf.TOOLS.mupdf_display_warnings(False)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rd(p):
    with Path(p).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def docs():
    return [d for d in rd(OLD/'pdf_unique.csv') if d['status']=='indexed'and int(d['pages'])>int(d['text_pages'])]
def targets():
    result=[]
    for r in docs():
        assert sha(r['file'])==r['sha256']
        with pymupdf.open(r['file'])as f:
            for i,page in enumerate(f,1):
                if int(r['text_pages'])>0:
                    from unicodedata import normalize
                    if len(' '.join(normalize('NFKC',page.get_text()).split()))>120:continue
                result.append([r['file'],i,int(r['text_pages'])==0])
    return result
def worker(args):
    name,choices=args
    # Each process owns its own MuPDF context.
    engine=subprocess.Popen(['powershell.exe','-NoProfile','-NonInteractive','-File',str(D/'Read-Rasters.ps1')],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    prev=None;doc=None
    log=D/f'work{name}.jsonl'
    complete=set()
    if log.exists():
        for row in log.read_text(encoding='ascii').splitlines():complete.add(tuple(json.loads(row)[:2]))
    with log.open('a',encoding='ascii')as dst:
        for k,(path,i,isfull)in enumerate(choices):
            if (path,i) in complete:continue
            if path!=prev:
                if doc is not None:doc.close()
                doc=pymupdf.open(path);prev=path
            page=doc[i-1];res=[]
            for limit in ([1660,2450]if isfull else [2060]):
                try:
                    scale=limit/max(page.rect.width,page.rect.height)
                    pic=page.get_pixmap(matrix=pymupdf.Matrix(scale,scale),colorspace=pymupdf.csGRAY)
                    payload=pic.tobytes('png')
                    engine.stdin.write(base64.b64encode(payload)+b'\n');engine.stdin.flush()
                    line=engine.stdout.readline()
                    if not line or line.startswith(b'ERR'):raise ValueError(line[:100])
                    text=base64.b64decode(line).decode('utf-8')
                    res.append([limit,hashlib.sha256(payload).hexdigest(),text,''])
                except Exception as e:res.append([limit,'','',str(e)[:140]])
            dst.write(json.dumps([path,i,isfull,res],ensure_ascii=True)+'\n');dst.flush()
            if k%125==0:print(name,k,'/',len(choices),flush=True)
    if doc:doc.close()
    engine.stdin.close();assert engine.wait()==0
def cached():
    with gzip.open(D/'ocr.jsonl.gz','rt',encoding='utf-8')as f:
        for line in f:yield json.loads(line)
def main():
    assert not(D.parent/'manifest.json').exists()
    n=4;plans=D/'plan.json'
    if len(sys.argv)>1 and sys.argv[1].isdigit():
        i=int(sys.argv[1]);worker((i,json.loads(plans.read_bytes())[i::n]));return
    allpages=targets()
    print('Target pages',len(allpages),flush=True)
    if not plans.exists():plans.write_text(json.dumps(allpages,indent=1,ensure_ascii=False),encoding='utf-8')
    assert allpages==json.loads(plans.read_bytes())
    runs=[subprocess.Popen([sys.executable,'-B',__file__,str(i)])for i in range(n)]
    codes=[p.wait()for p in runs]
    assert not any(codes),codes
    logs=[D/f'work{k}.jsonl'for k in range(n)]
    result={}
    for log in logs:
        for line in log.read_text(encoding='ascii').splitlines():
            row=json.loads(line);k=tuple(row[:3])
            assert k not in result
            result[k]=row
    assert len(allpages)==len(result)
    p=D/'ocr.jsonl.gz'
    with gzip.GzipFile(str(p),mode='wb',mtime=0)as out:
        for c in allpages:out.write((json.dumps(result[tuple(c)],ensure_ascii=False)+'\n').encode('utf-8'))
    assert all(v==result[tuple(k)]for k,v in zip(allpages,cached(),strict=True))
    print('Total pages',len(result),'errors',sum(bool(w[3])for z in result.values()for w in z[-1]),'SHA-256',sha(p))
if __name__=='__main__':main()
