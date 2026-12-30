"""Verify the sources, patent decisions and Ir-group evidence, entirely offline."""
from round9.w07.eutectic.index import D,P,load,digest,rd,csv,io,re,sys,json,defaultdict,Counter
from round9.w07.ir.w import doi
IR=D.parent/'ir'
def put(folder,name,body):
    path=folder/name
    if '--record'in sys.argv:
        assert not path.exists()
        path.write_bytes(body.encode('utf8'))
    assert body==path.read_bytes().decode('utf8')
def data(folder,name):
    return list(csv.DictReader((folder/name).open(encoding='utf-8-sig',newline='')))
def download(folder,n):
    rows=[json.loads(b)for b in (folder/'access.jsonl').read_bytes().splitlines()]
    ok=[r for r in rows if 'sha256'in r]
    assert (len(rows),len(ok))==n
    for v in ok:
        file=folder/v['name']
        assert digest(file)==v['sha256']and file.stat().st_size==v['size']and v['status']==200
    return {r['name']:r['url'] for r in ok}
def metadata():
    papers=defaultdict(lambda:{'title':'','source':set()})
    def insert(id,title,source):
        rec=papers[id.lower()];rec['source'].add(source)
        if not rec['title']:rec['title']=re.sub(r'<[^>]*>','',' '.join(title.split()))
    for code in ['ir2','ir3','ir4','ira','iry']:
        parts=load(IR/(code+'.json'))['message']['items']
        assert len(parts)==100
        for t in parts:insert(t['DOI'],''.join(t.get('title',[])),code)
    ss=load(IR/'xy21ss.json')['citations'];oc=load(IR/'xy21OC.json')
    assert len(ss)==148 and len(oc)==131
    for t in ss:
        ident=(t.get('externalIds')or{}).get('DOI')or's2:'+t['paperId']
        insert(ident,t.get('title')or'','S2')
    for t in oc:
        m=re.search(r'doi:(\S+)',t['citing'])
        insert(m[1]if m else t['citing'].split()[0],'','OC')
    for i,v in enumerate(doi):
        m=load(IR/f'm{i}.json')['message']
        assert m['DOI'].lower()==v and v in papers
    b=io.StringIO(newline='');w=csv.writer(b);w.writerow(['id','title','origin','title_match'])
    c=Counter()
    for k,r in sorted(papers.items()):
        a=r['source'];s=r['title']
        tag=bool(re.search(r'\biridium|Ir[^a-z]|NiIr|TaIr|IrTa|IrNi|W-Ni-Nb',s))
        w.writerow([k,s,'|'.join(sorted(a)),int(tag)])
        c['doi']+=k.startswith('10.')
        c['title']+=bool(s);c['match']+=tag
        c['S2+OC']+=('S2'in a and 'OC'in a)
        c['citation_union']+=('S2'in a or 'OC'in a)
    put(IR,'index.csv','\ufeff'+b.getvalue())
    print('Ir source index:',len(papers),dict(c))
def match():
    prior=P('round3/transition/ir_unconfirmed.tsv')
    aa=list(csv.DictReader(prior.open(encoding='utf8'),delimiter='\t'))
    b=data(IR,'compare.csv');new=data(IR,'reserve.csv')
    assert len(b)==len({a['formula']for a in b})==12
    assert {r['formula']:(r['location'][-1],r['Dmm'])for r in aa}=={r['formula']:(r['Li2019_F2d'],r['Li2019_mm'])for r in b if r['Li2019_mm']}
    assert sum(bool(r['Li2019_mm']and r['patent_row'])for r in b)==5
    assert {r['formula']:r['Li2022_mm']for r in b if r['Li2022_mm']}=={r['formula']:r['Dmm']for r in new}
    assert [r['patent_D_mm']for r in b if r['patent_row']]==list('22223112')
    subset=lambda r:(r['family'],r['system'],r['candidates'])
    assert list(map(subset,rd('decisions')))==[subset(r)for r in rd('groups')if int(r['candidates'])>=5]
    assert len(rd('decisions'))==10 and len(rd('groups'))==83
    assert len(rd('screen'))==24 and {v['pub']for v in rd('screen')}=={p.stem for p in D.glob('*.html')}
    hits=rd('formula_hits')
    assert len(hits)==961 and Counter(z['how']for z in hits)=={'table':41,'group':11,'formula':909}
    assert sum(int(z['outside'])for z in hits)==316
    assert len(rd('links'))==6200 and sum(int(i['count'])for i in rd('links'))==19806
    assert len(rd('npl'))==1375 and sum(int(i['count'])for i in rd('npl'))==2259
    web=load(D/'web.json')
    print('Web queries:',len(web),'groups,',sum(len(i['results'])for i in web),'title/URL records')
def evidence(dest,specs):
    blocks=[];docs={}
    for path,prefix,url,numbers in specs:
        docs[path]=dict(filename=path,url=url,sha256=digest(dest/path),method='builtin_vlm',scope='selected evidence pages',requested=list(numbers),reviewed=list(numbers),gaps=[])
        for pg,(tag,note)in numbers.items():
            asset=f'{prefix}_{pg}.jpg'
            blocks.append(dict(id=asset[:-4],document=path,page=pg,order=1,type=tag,content=note,asset=asset,asset_sha256=digest(dest/asset)))
    put(dest,'extraction.json',json.dumps(dict(documents=list(docs.values()),schema=list(blocks[0])),indent=1,ensure_ascii=False)+'\n')
    put(dest,'blocks.jsonl',''.join(json.dumps(u,ensure_ascii=False)+'\n'for u in blocks))
    put(dest,'document.md','# Выборочные страницы источников\n\n'+'\n\n'.join(f"## [{u['id']}, PDF с. {u['page']}]({docs[u['document']]['url']}#page={u['page']})\n\n{u['content']}\n\n![{u['id']}]({u['asset']})"for u in blocks)+'\n')
def main():
    u=download(D,(31,31));v=download(IR,(44,30));metadata();match()
    evidence(D,[('CN101497973B.pdf','CN101497973B',u['CN101497973B.pdf'],{
      4:('method','§ 0016 допускает 50% аморфной фазы. Общая формулировка в § 0022 не задаёт предел для каждого сплава.'),
      5:('table','Табл. 1. При 40 K/мин для № 2 Lu55Al25Co20 даны Tg, Tx, Tm и Tl в К соответственно 701, 781, 1127 и 1167. Для № 6 Lu60Al30Co10 указаны 714, 797, 1131 и 1173. Графы диаметра нет.'),
      6:('figure','На рис. 1 диаметры 3 и 5 мм относятся к Lu39Y16Al25Co20. Эту диаграмму нельзя отнести к тройке.'),
      7:('figure','На рис. 2 Lu45Zr10 расходится с таблицей, где у №5 Lu40Zr15. Температурные кривые не показывают предельных диаметров.')}),
      ('../../../round3/transition/CN108977737A.pdf','ir','https://patentimages.storage.googleapis.com/7e/0f/dc/6c33c7590761a7/CN108977737A.pdf',{
      4:('definition','§ 0016. Общий порог допускает частично кристаллическое состояние. Для переноса на полностью аморфные стержни нужны дополнительные доказательства.'),
      5:('methods','§§ 0035–0041. Всасывание в водоохлаждаемую форму из меди, дуговая плавка в аргоне. Для № 1 указано до 2 мм. Для всех образцов верхний предел не задан.'),
      6:('protocol','§§ 0042–0048. № 1–4 с рентгенофазовым подтверждением. Для № 7 указано критическое значение 3 мм. Есть дополнительные электронно-микроскопические данные.'),
      7:('table','Табл. 1. Для № 1–4 видны 2 мм, № 7 — 3 мм, № 8 — 1 мм. У № 10 вместо Ta присутствует Nb. Заголовок D (мм).'),
      8:('table','Табл. 1, № 25. Ir20Ni40Ta40, 2 мм. Состав и размер повторены в Li 2019, рис. 2d.'),
      9:('figure','Рентгенограммы группы образцов не задают индивидуальные пределы всех 34 строк.')})])
    evidence(IR,[('xy21.pdf','xy21',v['xy21.pdf'],{
      2:('results','Справа под рис. 1. Отливка всасыванием в медную форму. Для Ir10Ni55Ta35 и Ir10Ni50Ta40 указаны полностью аморфные стержни более 4 мм. Сопоставление с Ir33Ni28Ta39 при 3 мм относится к прежней работе.'),
      3:('figure','Рис. 2d. Выделенные точки объёмного стекла и цветовой фон карты для напылённых образцов относятся к разным методикам.'),
      4:('results','Внизу страницы есть отсылка к рис. 10 приложения по Ir20Co40Ta40. Предельный диаметр по этой отсылке установить нельзя.'),
      5:('control','Карта показателя по дифракции не является серией Dmax.'),
      6:('control','Сопоставления с другими системами не дают дополнительных индивидуальных пределов для двух стержней Ir–Ni–Ta.'),
      9:('methods','Раздел методов различает осаждение тонких плёнок и получение объёмных образцов в медной форме.')})])
    labels={0:['Приготовление библиотеки лазером в аргоне. Три компонента W, Ni и Nb.','Ряды микрофотографий и XRD.','Номинальная доля аморфной фазы, %.','График Lc в мкм и Rc, единица оси диаметром не обозначена.','Литьё стержней показано в верхнем сравнительном маршруте. Нет значений критического диаметра.'],
      2:['Только Ir35Ni25Ta40 и четверной состав с B.','Контрольная кривая XRD для исходного материала подписана as-spun.'],
      3:['Та же пара составов, XRD и DSC.','Коррозионные характеристики этой пары.'],
      6:['Напыление на библиотеку, EDX и XRD.','Аморфные и кристаллические участки карты, ширина пика и параметры коррозии.'] }
    md='# Рисунки издателя\n\n'
    for i,items in labels.items():
        for j,t in enumerate(items,1):
            name=f'm{i}gr{j}.jpg'
            md+=f'## [Работа](https://doi.org/{doi[i]}) · [рис. {j}]({v[name]})\n\n{t}\n\n![Рис. {j}]({name})\n\n'
    put(IR,'figures.md',md)
if __name__=='__main__':main()
