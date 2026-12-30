from round9.w06.minor.fetch import *
terms=['"bulk glassy alloys"','"bulk metallic glasses"','"bulk amorphous alloys"','"glass-forming ability"',
       '"ternary" AND "bulk metallic"','"minor" AND "bulk metallic"','"microalloying" AND "glass"',
       '"glass forming" AND "addition"','"bulk glassy alloy"','"bulk amorphous alloy"','"casting diameter" AND "glass"']
def collect(idx,page):
    p=get(f'oaire{idx}.json' if page==1 else f'oaire{idx}_{page}.json','https://api.openaire.eu/search/publications?'+urlencode({'title':terms[idx],'format':'json','size':50,'page':page}),timeout=22)
    if p is None:return 0
    a=json.loads(p.read_bytes())['response'];n=int(a['header']['total']['$'])
    print('openaire',idx,page,n,flush=True)
    return n
if __name__=='__main__':
    for i in ([4,5,6,7,8,9,10] if len(sys.argv)==1 else list(map(int,sys.argv[1:]))):
        n=collect(i,1)
        time.sleep(1.6)
        if len(sys.argv)>1:
            for j in range(2,1+min(11,(n+49)//50)):
                if not collect(i,j):break
                time.sleep(1.4)
