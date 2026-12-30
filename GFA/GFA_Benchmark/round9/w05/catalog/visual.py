"""Evidence ledger, selected pages read visually on the local machine."""
from round9.w05.catalog.screen import D,P,hashlib,json,load,sys
def digest(n):return hashlib.sha256((D/n).read_bytes()).hexdigest()
def check():
    src={
        'meng':('../../../round3/transition/TaNiCo.pdf','https://doi.org/10.1016/j.jnoncrysol.2011.01.020'),
        'tm':('../../../round3/light/Tm2.pdf','https://doi.org/10.1063/1.2908047'),
        'ce':('JALCOM-6.pdf','https://doi.org/10.1016/j.jallcom.2024.176070'),
        'w':('../../../round6/light/Walt2612.pdf','https://borowiecki.dev/pdf/2612.21314'),
        'fe':('Fe_99a7ae4.pdf','https://doi.org/10.17632/jy9skrx74g.5')}
    rows=[('tm',1,'141906-1','text','Методика и абзац о рис. 1. Образец Tm55Al25Co20 диаметром 3 мм. Максимум не указан.'),
          ('tm',2,'141906-2','table and plot','Таблица I, строка 2. Для Tm55Al25Co20 температуры Tg, Tx, Tl равны 678, 733, 1180 K. Рис. 1, верхняя красная кривая XRD для d = 3 мм. Нижняя d = 5 мм относится к Tm39Al25Co20Y16.'),
          ('tm',3,'141906-3','text','Конец статьи. Дополнительных численных предельных диаметров для тройки не выявлено.'),
          ('ce',2,'2','section and plot','§ 2 и рис. 1. Ce60Ni25Al(15−x)Gax, x = 0, 4, 8, 15. Ленты 40–50 мкм, колесо 40 м/с. Около 1 мм имеет отверстие сопла.'),
          ('w',1,'1','abstract','Исследована четырёхкомпонентная система W–Co–Ta–B.'),
          ('w',3,'3','text','Шесть аморфных составов W34.5–W46. Во всех есть 5 ат.% Ta наряду с Co и B. Диаметры от 1 до 2 мм, 2 мм у W38Co41Ta5B16. Первичный опыт не является тройным.'),
          ('w',50,'SI 32','table','Продолжение табл. S6, внизу пять La–Al–C со ссылкой 204. Колонка диаметра в мм отсутствует.'),
          ('fe',1,'1','text','Appendix A. Авторы отмечают расхождения между источниками, включая случай, когда размер механического образца переносили как предельный. На странице указана версия 4, скачан депозит версии 5.')]
    rows+=[('meng',2,1787,'abstract and methods','Аннотация связывает лучшую GFA системы с критическим диаметром 2 мм. § 2 описывает дуговую плавку в аргоне, всасывание в медную форму, стержни разных диаметров, XRD Cu Kα. Ленты изготовлены отдельно.'),
           ('meng',3,1788,'figure and text','§ 3. При диаметре 2 мм вверху Ta42Ni38Co20 и внизу Ta42Ni42Co16 содержат кристаллические фазы. В центре Ta42Ni40Co18 даёт аморфное гало, подтверждение ДСК на рис. 1b. В правой колонке для лучшего состава критический диаметр около 2 мм. Рис. 2 относится к лентам.'),
           ('meng',4,1789,'conclusion','В выводах указаны Ta42Ni40Co18 и аморфный стержень 2 мм. В тексте не приведён размер следующей неудачной отливки.'),
           ('meng',5,1790,'references','Библиография, новых размеров нет.')]
    docs={};blocks=[]
    for k,p,printed,t,note in rows:
        file,url=src[k];asset=k+'_'+str(p)+'.png'
        if file not in docs:docs[file]=dict(filename=file,url=url,sha256=digest(file),method='builtin_vlm',scope='selected evidence pages',requested=[],reviewed=[],gaps=[])
        docs[file]['requested'].append(p);docs[file]['reviewed'].append(p)
        blocks.append(dict(id=asset[:-4],document=file,page=p,print_page=printed,order=1,type=t,content=note,asset=asset,asset_sha256=digest(asset)))
    out={'extraction.json':json.dumps(dict(documents=list(docs.values()),schema=list(blocks[0])),ensure_ascii=False,indent=1)+'\n',
         'blocks.jsonl':''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),
         'document.md':'# Выборочные визуальные проверки\n\n'+'\n\n'.join(f"## [{v['id']}, с. {v['print_page']}]({docs[v['document']]['url']})\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n'}
    for n,s in out.items():
        if '--record'in sys.argv:(D/n).write_bytes(s.encode())
        assert s==(D/n).read_text(encoding='utf8')
    assert digest('rc29125236.zip')==digest('../../../raw/rcoff/D12.zip')
    assert digest('../../../round3/transition/TaNiCo.pdf')==digest('../../../round4/light/TaNiCo.pdf')
if __name__=='__main__':check()
