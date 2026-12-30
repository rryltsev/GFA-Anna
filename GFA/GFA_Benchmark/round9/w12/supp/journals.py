"""Public metadata and article attachments for optical triage, no macros or downloaded scripts."""
from round9.w12.supp.mining import *
def cross(n):
    items=[]
    if n==1:
        items+=[
           ('8037.pdf','https://iopscience.iop.org/article/10.1088/1402-4896/ae8ac8/pdf'),
           ('10354.pdf','https://iris.unito.it/retrieve/2e4e5f9d-1adb-49de-883b-10c8fcb8d1a1/metals-15-00763.pdf'),
           ('6736.html','https://www.nature.com/articles/s41598-022-15981-2'),
           ('6846.pdf','https://www.rsc.org/suppdata/d3/nr/d3nr04380k/d3nr04380k1.pdf'),
           ('11010.json','https://api.figshare.com/v2/articles/13202912'),
           ('9615.json','https://api.datacite.org/dois/10.22028/d291-46706')]
        for i in [692,695,699,717,1066,1175]:
            items.append((str(i)+'.html','https://link.springer.com/article/'+A[i]['doi']))
        for i in [7192,7622,7631,8037]:
            items.append((str(i)+'_fg.json','https://api.figshare.com/v2/articles?resource_doi='+quote(A[i]['doi'],safe='')))
    if n==2:
        for i in [692,695,699,717,1066,1175,6736]:
            a,b,c,d=A[i]['doi'].split('/')[1][1:].split('-')
            u='https://static-content.springer-cdn.net/esm/art%3A'+A[i]['doi'].replace('/','%2F')+'/MediaObjects/'
            for e in ['xlsx','docx','pdf','zip']:
                fn=f'{a}_{int(b)+2000}_'+('Article'if i==6736 else 'MOESM')+f'_{int(c)}'
                tail=f'{a}_{int(b)+2000}_{int(c)}_MOESM1_ESM.{e}'
                items.append((str(i)+'_1.'+e,u+tail))
    if n==3:
        for i in [692,695,699,717,1066,1175,6736,7192,7622,7631,8037,9241,9615,10354,11010]:
            items.append((str(i)+'_oa.json','https://api.openalex.org/works/https://doi.org/'+A[i]['doi']))
    pool(fetch,items)
if __name__=='__main__':cross(int(sys.argv[1]))
