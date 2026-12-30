from round9.w05.catalog.extra import *
def datasets():
    x={}
    for i in ('13863768','24476151'):
        s=read('zen'+i+'.json')['files'][0]
        x[s['key']]=(s['links']['self'],s['size'],s['checksum'][4:])
    for m in read('mdy.json'):
        if m['filename'].startswith('EM'):continue
        x[m['filename'].replace(' ','_')]=(m['content_details']['download_url'],0,'')
    get(x)
    for m in read('mdy.json'):
        p=D/m['filename'].replace(' ','_')
        if p.exists():assert sha256(p.read_bytes()).hexdigest()==m['content_details']['sha256_hash']
def meta():
    x={}
    for j in range(5,9):
        q={'query':filters[0],'resource-type-id':'dataset','page[size]':50,'page[number]':j,'fields[dois]':'doi,titles,publicationYear,publisher,url,descriptions,relatedIdentifiers'}
        x['part'+str(j)+'.json']=('https://api.datacite.org/dois?'+urlencode(q),0,'')
    get(x)
if __name__=='__main__':datasets();meta()
