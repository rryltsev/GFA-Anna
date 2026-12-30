"""Bibliography of Landolt 2011 volumes distinct from the older D01 training list. NO added measurements."""
from round9.w03.lit.refs import *
isbns=['9783642034817','9783642138508','9783642141331']
def retrieve():
    for k,isbn in enumerate(isbns,1):
        url='https://api.crossref.org/works?'+urlencode({'filter':'isbn:'+isbn,'rows':500,'select':'DOI,title,reference,ISBN,page,container-title'})
        net.fetch((f'isbn{k}.json',url))
        p=D/f'isbn{k}.json'
        if p.exists():
            x=js(p.name)['message']
            print(x['total-results'],len(x['items']))
            if x['items']:continue
        url='https://api.crossref.org/works?'+urlencode({'filter':'isbn:'+str(int(isbn[:-1])-1)+str([0,2,4][k-1]),'rows':500})
        net.fetch((f'print{k}.json',url))
def figures():
    stem='https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs11669-013-0222-5/MediaObjects/'
    q=[(f'fg{i}.gif',stem+f'11669_2013_222_Fig{i}_HTML.gif')for i in [1,2,3,4,5,6]]
    q+=[(f'fg{i}.jpg',stem+f'11669_2013_222_Fig{i}_HTML.jpg')for i in [1,2,3,4,5,6]]
    q+=[('fromcl.pdf','https://iopscience.iop.org/article/10.1088/0022-3727/40/15/R01/pdf')]
    net.parallel(q)
if __name__=='__main__':retrieve();figures()
