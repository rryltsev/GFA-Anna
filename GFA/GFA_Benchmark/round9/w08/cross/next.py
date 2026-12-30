"""Small method-based shortlist for the following wave, not results."""
from round9.w08.cross.index import *
def main():
    links=table('linked');out=[]
    for branch,indices,check in [
        ('route',[405,730],'Проверить одинаковые ли условия для разных составов, геометрию, способ перевода скорости охлаждения в диаметр.'),
        ('light',[663,1502],'Искать третью добавку в серии и предельный размер цилиндра. Исключить толщины и образцы пайки.'),
        ('Fe/Co',[529,543,909,623],'Проверить количество компонентов, чистую аморфность и вариацию размеров.'),
        ('general',[493,155,95,1276,1498,1512],'Сопоставить семейство и примеры, отделить композиты и полосу. Особое внимание двум идентичным заголовкам US.')]:
        for i in indices:
            v=links[i]
            assert v['old_links']==v['covered']=='0'
            out.append([branch,i,v['pub'],v['title'],v['sources'],v['via'],check,'https://patents.google.com/patent/'+v['pub']+'/en'])
    write('next','route row publication title discovered_in relation question url',out)
    print('Method leads',len(out))
if __name__=='__main__':main()
