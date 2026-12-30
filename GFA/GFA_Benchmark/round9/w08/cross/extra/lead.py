"""Selected records from the merged index. Public metadata & open panels."""
from round9.w08.cross.fetch import net,load,ThreadPoolExecutor,P,sys
from round9.w08.cross.index import table,csv
U=P('round9/w08/')
D=U/'cross/extra'
def papers():
    return list(csv.DictReader((U/'union.csv').open(encoding='utf-8-sig')))
def main():
    net.D=D
    rows=papers()
    for i in [1278,3824,2605,2137,687,3148]:
        doi=rows[i]['doi'];print(i,doi)
        net.get(f'key{i}.json','https://api.crossref.org/works/'+doi)
        net.get(f'se{i}.json','https://api.semanticscholar.org/graph/v1/paper/DOI:'+doi+'?fields=title,abstract,openAccessPdf')
    for i in [1278,2137,687]:
        p=load(D/f'key{i}.json')['message']['alternative-id'][0]
        assert p.startswith('S')and p.isalnum()
        for j in range(1,4):net.get(f's{i}_{j}.jpg',f'https://ars.els-cdn.com/content/image/1-s2.0-{p}-gr{j}.jpg')
if __name__=='__main__':main()
