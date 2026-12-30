from round9.catalog.fetch import *
def read(f):return json.loads(f.read_text(encoding='utf-8'))
targets=['Mrinmoy-1601','xuhegg','kangyuanli','fsa30','miwa0-0','Coder-philosopher','ParijatSutradhar04','shinekamal2030','BTemuujin','ktksrv','YongChaoLiang','manju838','pouriamoh','GeorgeHSIUNG','Shalin-Chakraborty','ali-elite','vitto4','wuhan-highdam','reyralph19','Walid-Chanane','chr1shr']
repos={x['full_name']:x['default_branch'] for f in sorted(folder.glob('github*.json')) for x in read(f)['items'] if x['owner']['login'] in targets and not x['name']=='Dmax-ProtoNet'}
def index():
    return {i:(name,repos[name]) for i,name in enumerate(sorted(repos))}
def listing():
    row=[]
    for i,(name,branch) in index().items():
        dest=folder/f'tree{i}.json'
        if not dest.exists():continue
        a=read(dest)
        for o in a['tree']:
            if o['type']=='blob' and re.search(r'\.(csv|xlsx?|json|tsv|zip|txt|parquet|dat|md)$',o['path'],flags=re.I):
                row.append(dict(repo=name,branch=branch,id=i,path=o['path'],size=o['size'],sha=o['sha']))
    return row
if __name__=='__main__':
    parallel([(f'acssupp{x["id"]}.json',x['url']) for x in read(folder/'figshare.json')]+[(f'tree{i}.json',f'https://api.github.com/repos/{name}/git/trees/{branch}?recursive=1') for i,(name,branch) in index().items()])
    (folder/'list.json').write_text(json.dumps(listing(),ensure_ascii=False,indent=1),encoding='utf8')
