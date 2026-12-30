"""Evidence in the supplementary title search. Offline, rendered pages read visually."""
from round9.w06.minor.papers import D,records,entries,json,sys,sha256,csv
def digest(name):return sha256((D/name).read_bytes()).hexdigest()
def get(name):return json.loads((D/name).read_bytes())
def check():
    jobs=[json.loads(z)for z in(D/'access.jsonl').read_text(encoding='utf8').splitlines()]
    valid=[z for z in jobs if z.get('code')==200]
    assert len(jobs)==127 and len(valid)==111
    for z in valid:assert digest(z['name'])==z['sha256'] and (D/z['name']).stat().st_size==z['size']
    assert len(entries)==28 and len(records)==378
    for k in entries:assert get('item%d.json'%k)['message']['DOI'].lower()==records[k]['doi'].lower()
    assert len(get('web.json'))==32 and sum(len(v['results'])for v in get('web.json'))==355
    docs={};blocks=[]
    def add(k,p,pr,t,note):
        doi={'Nd':records[292]['doi'],'Nd97':'10.2320/matertrans1989.38.1027','Tb':records[54]['doi'],'Tm':records[348]['doi']}[k]
        file=k+'.pdf';asset=f'{k}_{p}.png'
        if file not in docs:docs[file]=dict(filename=file,url='https://doi.org/'+doi,sha256=digest(file),method='builtin_vlm',scope='selected evidence pages',requested=[],reviewed=[],gaps=[])
        docs[file]['requested'].append(p);docs[file]['reviewed'].append(p)
        blocks.append(dict(id=asset[:-4],document=file,page=p,print_page=pr,order=1,type=t,content=note,asset=asset,asset_sha256=digest(asset)))
    add('Nd',1,670,'methods and results','§ 2. Стержни 0,5–2 мм, всасывание в медную форму с водяным охлаждением, Ar, XRD Mo Kα. Ленты 25–145 мкм. § 3 связывает кристаллическую структуру со стержнями без Al.')
    add('Nd',2,671,'table and plot','Табл. 1, верхний блок, строка 6. При 1,8 мм Nd50Fe40Si10 кристаллический, температура плавления 947 К. В нижнем блоке Nd50Fe40Al10 аморфный при 1,8 мм. На рис. 1 у стержней знак диаметра, серии 0,6 и 1,8 мм. Измеряли магнитные свойства. Структура стержня 0,6 мм отдельно здесь не определена.')
    add('Nd97',2,1028,'figure','Рис. 1. Nd60Fe30Si10, в тонких лентах стекло, в том числе при 107 мкм. При 122 мкм есть α-Nd. Диаметр стержня не задан.')
    add('Nd97',4,1030,'conclusion','В заключении предел порядка 110 мкм относится к ленте. Обозначение с Al в заключении расходится с Si на рис. 1.')
    add('Tb',2,2,'methods','§ 2. Tb65Ni(35−x)Cox при x = 0, 10, 20, 30. Медное колесо, скорость 30 м/с. Ленты шириной около 3 мм и толщиной около 40 мкм.')
    add('Tm',2,2,'methods','§ 2. (Tm67Cu33)80Al20. Скорость колеса 40 м/с, толщина ленты около 30 мкм.')
    images=[
      (191,1,'jpg','Дифрактограммы с (Ti,Zr) и (Cu,Ni). Из обозначения TiCu в заголовке нельзя вывести набор тройных сплавов с Ta.'),
      (321,1,'jpg','Линии x = 0, 0,05, 0,1, 0,15, 0,16. Указаны Cu и Pr, чисел критического диаметра нет.'),
      (351,1,'jpg','Изображение волокна. 1 мм относится к масштабной линейке. Индексы Co90Nb10Ta3 в заголовке не нормированы на 100.'),
      (370,1,'jpg','Среди подписей исходная тройка Al85Ni7Er8. При замещениях появляются четверные составы.'),
      (295,1,'png','Магнитные измерения в зависимости от состава, без индивидуальных критических диаметров.'),
      (295,2,'png','Магнитные измерения в зависимости от температуры.'),
      (9,1,'png','Hf70Pd20Ni10, рентгенограммы при нагреве. Новых индивидуальных критических диаметров здесь нет.')]
    detail='# Рисунки издателя\n\n'
    for k,g,e,t in images:
        name=f'f{k}_gr{g}.';pic=name+e
        url=next(z['url']for z in valid if z['name'].startswith(name))
        detail+=f"## [Позиция {k}](https://doi.org/{records[k]['doi'].replace('(','%28').replace(')','%29')}) · [рис. {g}]({url})\n\n{t}\n\n![Рис. {g}]({pic})\n\n"
        assert (D/pic).stat().st_size>1000
    out={'extraction.json':json.dumps(dict(documents=list(docs.values()),schema=list(blocks[0])),ensure_ascii=False,indent=1)+'\n',
         'blocks.jsonl':''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),
         'document.md':'# Выборочные визуальные проверки\n\n'+'\n\n'.join(f"## [{v['id']}, с. {v['print_page']}]({docs[v['document']]['url']})\n\n{v['content']}\n\n![{v['id']}]({v['asset']})"for v in blocks)+'\n',
         'figures.md':detail}
    for n,s in out.items():
        if '--record'in sys.argv:
            assert not (D/n).exists()
            (D/n).write_bytes(s.encode())
        assert s==(D/n).read_text(encoding='utf8')
    print('127 retrievals, 111 successful, 28 metadata, 4 PDFs, 7 publisher illustrations verified')
if __name__=='__main__':check()
