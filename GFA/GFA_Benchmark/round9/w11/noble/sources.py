from pathlib import Path as P
import json, hashlib,csv
records = []
for f in sorted(P('.').glob('*.meta.json')):
    meta = json.loads(f.read_text(encoding='utf8'))
    if meta.get('pages')==0 and P(meta['name']+'.partial').exists():meta['name']+='.partial'
    if 'sha256' in meta and P(meta['name']).exists():
        assert meta['sha256']==hashlib.sha256(P(meta['name']).read_bytes()).hexdigest()
        if meta.get('pages')==0:meta['error']='No PDF pages. Truncated transfer, not used.'
    elif 'error' in meta:
        meta.pop('sha256',None)
    else:raise AssertionError(meta['name'])
    records.append([meta.get(k,'') for k in 'name,source,status,error,size,sha256,time'.split(',')])
with open('sources.csv','w',newline='',encoding='utf-8') as fp:
    w = csv.writer(fp)
    w.writerow('name,source,status,error,size,sha256,time'.split(','))
    w.writerows(records)
print(len(records), 'requests,', sum(bool(x[-2]) for x in records), 'saved files')
