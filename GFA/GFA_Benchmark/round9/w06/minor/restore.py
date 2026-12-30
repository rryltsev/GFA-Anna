from round9.w06.minor.repository import *
if __name__=='__main__':
    for j in range(6,11):
        if not collect(2,j):
            for q in [2*j-1,2*j]:
                url='https://api.openaire.eu/search/publications?'+urlencode({'title':terms[2],'format':'json','size':25,'page':q})
                get(f'half2_{q}.json',url);time.sleep(1.2)
        time.sleep(1.3)
    for i in range(1,5):
        get(f'phrase{i}.json','https://api.crossref.org/works?'+urlencode({'query.title':['','bulk glassy alloys','bulk amorphous alloy','glass forming ability','bulk metallic glass'][i],'filter':'type:journal-article','offset':500,'rows':500,'select':'DOI,title,published'}))
        time.sleep(1.2)
