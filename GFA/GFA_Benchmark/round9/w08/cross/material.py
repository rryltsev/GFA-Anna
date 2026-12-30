"""Public records and patent documents for visual screening."""
from round9.w08.cross.fetch import *
from round9.w08.cross.index import table
def plus():
    pub=table('linked')
    return [pub[i]['pub']for i in [47,43,457,562,575,909,38,2,543,493,1335,1502,405,225,356,802,623,81,61,1088,1311]]+['TR201904074A2','TR202419691B']
def extra():
    for n in [v['pub']for v in table('leads')if not v['family']]+plus():
        p=patent(n)
        if not p and n==plus()[1]:break
def titles():
    def items(prefix,num):return load(D/f'{prefix}{num}.json')['message']['items']
    z=list(dict.fromkeys([t['DOI']for i in range(5)for t in items('t',i)]))
    return [z[j]for j in [16,145,319,323,417,428,455,482,538]]+['10.1016/j.jmrt.2020.03.039','10.1016/j.jnoncrysol.2016.05.026','10.1007/s10973-022-11433-1','10.1002/kin.21518','10.1016/j.tca.2020.178858','10.1016/j.msea.2014.12.048']
def metadata():
    for i,doi in enumerate(titles()):
        get(f'key{i}.json','https://api.crossref.org/works/'+doi)
def titles2():
    for i,q in enumerate(['platinum phosphorous Pt-based metallic glasses jewelry','bulk precious metal glass forming platinum palladium silver phosphorous Pt-Ag-P','platinum- and palladium-based bulk metallic glasses new compositions','bulk metallic glasses ternary Pd Pt P']):
        get(f'pt{i}.json','https://api.crossref.org/works?query.title='+quote(q)+'&rows=150&select=DOI,title,alternative-id,author,published')
def figs(k):
    i,n=k
    file=D/f'key{i}.json'
    if not file.exists():return
    m=load(file)['message'];pii=m['alternative-id'][0]
    assert re.fullmatch('S[A-Z0-9]+',pii),pii
    for j in range(1,n+1):
        get(f'k{i}_g{j}.jpg',f'https://ars.els-cdn.com/content/image/1-s2.0-{pii}-gr{j}.jpg')
if __name__=='__main__':
    net.D=D
    with ThreadPoolExecutor(3)as pool:
        if '--fig'in sys.argv:
            list(pool.map(figs,[tuple(map(int,x.split(',')))for x in sys.argv[2:]]))
        else:
            for t in [pool.submit(fn)for fn in [metadata,extra,titles2]]:t.result()
