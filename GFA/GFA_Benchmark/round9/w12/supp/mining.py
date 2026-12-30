"""Follow-up of previously uninspected attachments using bibliographic identifiers."""
from round9.w12.supp.access import *
from collections import Counter
from hashlib import sha256
U=D.parents[1]/'w10/supp'
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
A=read(U/'literature.csv')
old={p['pii']for p in read(U/'tested.csv')+read(U/'coverage.csv')if p['pii']}
main=[2168,2247,2297,2298,2299,2304,2305,2740,4406,4445,4446,4492,4518,4525,4530,4641,4691,4703,4806,4810,5257,5259,5260,5263,5348,5371,5664,6186,6249,6254]
def get_meta(i):
    n=refname(i)
    if A[i]['pii']or (U/n).exists() or (D/n).exists():return
    x=inv('ref'+str(i),A[i]['doi'])
    return get(*x)
def refname(i):return f'ref{i}.json'
def pii(i):
    r=A[i];assert r['doi'].startswith('10.1016/') and r['tried']=='0'
    if r['pii']:return r['pii']
    p=D/refname(i)
    if not p.exists():p=U/p.name
    if not p.exists():return ''
    m=json.loads(p.read_bytes())['message'];assert r['doi']==m['DOI'].lower()
    return re.sub('[()-]','',(m.get('alternative-id')or [''])[0])
def check(i):
    p=pii(i)
    if not p:return ''
    assert re.fullmatch(r'S[0-9X]{16}',p)
    if p in old:return ''
    return p
def data(item):
    i,j,ext=item
    p=check(i)
    if not p:return
    tried={json.loads(s)['name']for s in (D/'access.jsonl').read_text(encoding='utf8').splitlines()}
    for e in ext.split(','):
        name=f'mmc{j}.'+e
        if (D/(str(i)+'_'+name)).exists():return
        if str(i)+'_'+name in tried:continue
        if file((str(i),p,name)):return
def process(nums,ext='xlsx,docx,pdf',j=1):
    pool(get_meta,nums)
    pool(data,[(i,j,ext)for i in nums])
if __name__=='__main__':
    if sys.argv[1]=='first':process(main)
    if sys.argv[1]=='other':process(list(map(int,sys.argv[2].split(','))),sys.argv[3],int(sys.argv[4]))
    if sys.argv[1]=='meta':pool(get_meta,list(map(int,sys.argv[2].split(','))))
    if sys.argv[1]=='fig':
        ks=list(map(int,sys.argv[2].split(',')))
        pool(get_meta,ks)
        pool(file,[(str(i),check(i),s)for i in ks if check(i) for s in sys.argv[3:]])
