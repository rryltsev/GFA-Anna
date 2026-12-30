"""Specific public supplements selected from the local union. Strictly exclude previously tested records and known binary studies."""
from round9.w10.supp.access import *
def formatted():
    articles=load('literature')
    previous=set(x['pii']for x in load('tested'))
    for p in sorted(D.glob('ref[0-9]*.json')):
        i=int(p.stem[3:]);r=articles[i]
        m=json.loads(p.read_bytes())['message']
        assert r['doi']==m['DOI'].lower()and r['pii']==''
        r['pii']=re.sub('[()\u002d]','',m['alternative-id'][0])
        if r['pii']in previous or i==2167:continue
        yield i,r
if __name__=='__main__':
    if '--gif'in sys.argv:
        pool(file,[(str(i),r['pii'],f'gr{j}.gif')for i,r in formatted() if str(i)==sys.argv[2]for j in map(int,sys.argv[3:])])
    elif '--small'in sys.argv:
        pool(file,[(str(i),r['pii'],f'gr{j}.jpg')for i,r in formatted() if str(i)==sys.argv[2]for j in map(int,sys.argv[3:])])
    elif '--large'in sys.argv:
        pool(file,[(str(i),r['pii'],f'gr{j}_lrg.jpg')for i,r in formatted() if str(i)==sys.argv[2]for j in map(int,sys.argv[3:])])
    elif '--images'in sys.argv:
        pool(file,[(str(i),r['pii'],f'gr{j}.jpg')for i,r in formatted()if i in map(int,sys.argv[2:])for j in range(1,5)])
    else:pool(supp,[(i,r,sys.argv[1])for i,r in formatted()])

