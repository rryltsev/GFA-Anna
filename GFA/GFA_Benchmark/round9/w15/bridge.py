"""Chemical scope of download requests, conditional on their listed targets. No fitting or imputations."""
from .integrate import *
def run(rec=False):
 mask,_,_=inputs()
 core={t['Система']for t in csvrows(V/'Сверка_120.csv',';')}
 details={int(t['№']):t for t in csvrows(D/'Проверка_запросов.csv',';')if t['Группа']!='phases'}
 q={int(v['№']):v for v in active('finish')if v['Ветка']=='Dmax'}
 assert len(q)==len(details)==39
 sources=collections.defaultdict(list);roles={}
 ext={triple(parse(v['formula'])):v['secondary_rows'] for v in csvrows(W/'w10/supp/pending.csv') if v['formula'].startswith('Al70')and v['diagnostic']=='20um_unverified'}
 assert len(ext)==5 and all(x.endswith('=0.02')for x in ext.values())
 for n,v in q.items():
    ss={'-'.join(sorted(t.split('–')))for t in re.findall(r'[A-Z][a-z]?–[A-Z][a-z]?–[A-Z][a-z]?',v['Система'])}
    if n==91:
        assert ss<set(ext)
        ss=set(ext)
    for s in sorted(ss):
        assert s not in sources or roles[s]==details[n]['Роль']
        sources[s].append(n);roles[s]=details[n]['Роль']
        if s in mask:assert n in [8,11,13,14]
        elif s in core:assert n in [12,82,97,108]
        else:assert details[n]['Роль']=='Новая тройка не подтверждена'
 assert {i for k in sources.values()for i in k}==set(details)
 upper={v['Система']:v for v in csvrows(D/'Предел_по_системам.csv',';')}
 output=[];m=[]
 for s,ns in sources.items():
    v=upper.get(s,{})
    prior=int(v.get('Чисел R8',0));current=int(v.get('Максимум чисел в серии за ночь',0))
    eligible=s not in mask and s not in core
    assert not eligible or prior in (0,3)
    if prior==3:assert s=='Al-Fe-Gd' and ns==[48]
    # A lower bound on missing values for continuing one already documented protocol.
    need=5-max(prior,current)if eligible else ''
    if eligible:m.append((need,s))
    output.append([s,roles[s],len(ns),', '.join(map(str,ns)),q[ns[0]]['Приоритет'],prior,current,need,ext.get(s,''),' | '.join(q[n]['DOI']for n in ns)])
 save('Карта_очереди.csv',['Тройка','Роль','Статей','№ в очереди','Наивысший приоритет','Чисел в резерве R8','Максимум чисел в одной серии W1–15','Минимальный дефицит при продолжении лучшей серии резерва','Источник гипотезы о № 91','DOI'],output,rec,';')
 print('Request triples',len(sources),sum(map(len,sources.values())),collections.Counter(roles.values()),'Dmax still needed',collections.Counter(e for e,s in m),'best six',sum(e for e,s in sorted(m)[:6]))
def local(rec=False):
 rr=csvrows(D/'local_links.csv')
 notes={8:'Приложение',11:'Китайская версия. Английский оригинал требуется для сопоставления',18:'Проектный обзор',28:'Полный текст HAL',29:'Карточка HAL и реферат ChemInform',41:'Проектный обзор',42:'Проектный обзор',45:'Печатная копия страницы Cambridge',72:'Тезисы конференции'}
 table=[]
 for r in rr:
    n=int(r['no'])
    if not r['file'].lower().endswith('.pdf')or not(r['title']or float(r['overlap'])>=.9 or r['doi']=='1'or r['alias']=='1'):continue
    if n in range(1,7):
        assert r['file'].startswith('round7/sources/');note='Оригинал пользователя'
    else:note=notes[n]
    table.append([n,r['file'],r['pages_or_paragraphs'],r['doi'],r['title'],r['overlap'],int(n<=6 or n==28),note,r['sha256']])
 assert len(table)==15 and len({w[0]for w in table})==15
 save('Локальные_PDF.csv',['№','Файл','Страниц','DOI','Где заглавие','Доля совпадений','Полный запрошенный PDF','Результат','SHA-256'],sorted(table),rec,';')
 assert len(csvrows(D/'review_links.csv'))==1 and csvrows(D/'review_links.csv')[0]['file'].endswith('agri62.html')
 assert len(csvrows(D/'review_files.csv'))==104
 bad=[r['file']for r in csvrows(D/'library.csv')if r['status']!='ok']
 assert len(bad)==3 and b'%%EOF'not in P(bad[0]).read_bytes()[-1024:]and js(bad[1])['success']==False and not P(bad[2]).stat().st_size
 if rec:print('Local candidates',len(table))
if __name__=='__main__':
 run('--record'in sys.argv);local('--record'in sys.argv)

