from round9.w05.catalog.retrieve import *
def iron():
    get({'iron.json':('https://data.mendeley.com/public-api/datasets/jy9skrx74g/files?folder_id=root&version=5',0,'')})
    tasks={}
    for x in read('iron.json'):
        n=x['filename'];m=x['content_details']
        print(n,m['size'])
        if n.lower().endswith(('.csv','.xlsx','.xls','.txt','.pdf')) and m['size']<10000000:
            tasks['Fe_'+x['id'][:7]+'.'+n.split('.')[-1]]=(m['download_url'],0,'')
    get(tasks)
if __name__=='__main__':iron()
