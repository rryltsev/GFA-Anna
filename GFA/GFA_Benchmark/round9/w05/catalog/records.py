from round9.w05.catalog.lookup import *
def start():
    r=[('zen.json','https://zenodo.org/api/records/22848120'),('zen.html','https://zenodo.org/records/22848120'),('casdc.html','https://instdb.iphy.ac.cn/dataDetails/6d88ac2865e8424aa993a0c0615e16dd')]
    r+=[('fs'+num+'.json','https://api.figshare.com/v2/articles/'+num)for num in ('14171255','14502135','7075649','7017254')]
    r+=[datacite(0,i)for i in (2,3)]
    fetch.parallel(r)
if __name__=='__main__':start()
