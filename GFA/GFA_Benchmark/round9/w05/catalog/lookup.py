"""Public registry metadata only. No client authentication or local data upload."""
from pathlib import Path
from urllib.parse import urlencode,quote
from round9.catalog import fetch
import json,re,sys
D=Path('round9/w05/catalog')
fetch.folder=D
filters=['"metallic glass" OR "metallic glasses"','"glass-forming ability" OR "glass forming ability" OR "glass forming abilities" OR "glass formability"','"非晶合金" OR "金属玻璃" OR "金属ガラス" OR "금속유리" OR "块体非晶"','"bulk amorphous alloy" OR "bulk amorphous alloys" OR "glassy alloys" OR "glassy alloy"']
def datacite(i,n):
    params={'query':filters[i], 'resource-type-id':'dataset','page[size]':200,'page[number]':n,'fields[dois]':'doi,titles,publicationYear,publisher,url,descriptions,relatedIdentifiers'}
    return f'dc{i}_{n}.json','https://api.datacite.org/dois?'+urlencode(params)
def init():
    tasks=[datacite(i,1) for i in range(len(filters))]
    tasks += [('oa'+str(i)+'.json','https://api.openalex.org/works?'+urlencode({'filter':f'type:dataset,title.search:{x}','select':'id,doi,title,publication_year,primary_location','per_page':200}))for i,x in enumerate(('metallic glass','glass forming ability','amorphous alloy','非晶合金'))]
    fetch.parallel(tasks)
def more():
    tasks=[]
    for i in range(len(filters)):
        fn=D/datacite(i,1)[0]
        if not fn.exists():continue
        a=json.loads(fn.read_bytes())
        print(i,a['meta']['total'],a['meta']['totalPages'],a['data'][0]['attributes'].keys()if a['data']else None)
        for j in range(2,min(a['meta']['totalPages'],8)+1):tasks.append(datacite(i,j))
    if '--fetch' in sys.argv:fetch.parallel(tasks)
if __name__=='__main__':
    if 'initial' in sys.argv:init()
    else:more()
