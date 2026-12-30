"""Check whether the deposited experimental critical cooling data preserve measured Dmax separately."""
from round9.w05.catalog.retrieve import *
def scan():
    get({f'fs{i}.json':('https://api.figshare.com/v2/articles/'+str(i),0,'') for i in (26142382,15160197)})
    tasks={}
    for i in (26142382,15160197):
        f=read('fs%d.json'%i)
        for x in f['files']:
            n=x['name'];print(x['id'],n,x['size'])
            if 0<x['size']<30000000 and n.lower().endswith(('.csv','.xlsx','.zip','.txt','.md'))and re.search('table|data|readme|exp|supple|alloy|full|input|critic',n.lower()):
                tasks['rc'+str(x['id'])+'.'+n.split('.')[-1]]=(x['download_url'],x['size'],x['computed_md5'])
    if sum(v[1]for v in tasks.values())<50000000:get(tasks)
if __name__=='__main__':scan()
