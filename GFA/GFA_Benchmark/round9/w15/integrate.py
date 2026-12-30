"""Signed snapshot to queue disposition, direct chemistry exclusion and evidence per unique nominal."""
from .base import *
from .collect import old,scope,doi,get_oa
from round9.w14.audit import key,parse,triple,F,inputs

def verify_catalog(rec=False):
 if rec and not (D/'finish').exists():snapshot('finish')
 assert len(list((D/'finish').iterdir()))==7
 before={int(v['№']):v for v in active()}
 pending={int(v['№']):v for v in active('finish')}
 done={int(v['№']):v for v in csvrows(D/'finish/Получены_09.csv',';')}
 reviewed={}
 for name,k in [('bulk',13),('rare',26),('phases',7)]:
    rr=csvrows(D/name/'review.csv');assert len(rr)==k
    for v in rr:
        n=int(v['no'])
        assert n not in reviewed and v['priority']==pending[n]['Приоритет'],n
        assert doi(v['doi'])==doi(pending[n]['DOI']) and v['locator'] and v['reason']
        reviewed[n]=(name,v)
 assert set(pending)==set(before)-{25,26}|{112} and len(active('finish'))==len(pending)==86
 assert set(done)=={25,26,28} and not set(pending)&set(done)
 assert set(i for i in set(before)&set(pending) if before[i]['Приоритет']!=pending[i]['Приоритет'])=={7,16,17,51,52,62}
 assert set(i for i,r in pending.items()if r['Ветка']=='Dmax')==set(i for i in reviewed if reviewed[i][0]!='phases')
 assert [i for i,r in pending.items()if r['Приоритет']=='Первая очередь']==[47,9,108,104,61,21,105]
 for title,fn in [('Все',lambda r:True),('Новые',lambda r:r['Добавлена']=='да'),('Приоритет',lambda r:r['Приоритет']=='Первая очередь')]:
    data=read(D/'finish'/(title+'_DOI_09.txt')).splitlines()
    assert data==[pending[k]['DOI']for k in (sorted(pending)if title=='Новые'else pending) if fn(pending[k])] and len(data)=={'Все':86,'Новые':57,'Приоритет':7}[title]
 for v in pending.values():
    assert all(t.strip()for t in v.values())and doi(v['DOI'])==doi(v['Ссылка'])
    assert v['DOI'] in read(D/'finish/Очередь_09.md')
 for i,z in done.items():
    assert P(z['Файл']).stat().st_size>1000
    assert (P(z['Файл']).read_bytes()[:4]==b'%PDF')==(i==28)
 users={doi(a['doi']):f for f,a in js(A/'sources/source.json').items()}
 for f,a in js(A/'sources/source.json').items():assert sha(A/'sources'/f)==a['sha256']
 archive=old();x=scope();x[112]=pending[112]['DOI']
 assert len({doi(k)for k in x.values()})==112 and len(x)==112
 cr={int(t['no']):t for t in csvrows(D/'references.csv')}
 fresh=js(S/'chen112.json')['message']
 z=js(S/'chen112_op.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']
 assert (doi(x[112]),'OpenAIRE','CLOSED')in [a[:3]for a in get_oa(z)]
 cr[112]=dict(canonical=fresh['DOI'],title=fresh['title'][0],OpenAIRE='CLOSED',OpenAlex='',source='round9/w15/meta/chen112.json')
 assert {i for i in x if doi(x[i])in users}==set(range(1,7))
 mask,_,_=inputs()
 strict={v['Система'] for v in csvrows(V/'Сверка_120.csv',';')}
 status=[];checks=[]
 for i,d in x.items():
    y=cr[i];assert doi(y['canonical'])==doi(d) and P(y['source']).is_file()
    oi=before.get(i,{}).get('Приоритет','')
    if i in pending:
        a=pending[i];assert doi(a['DOI'])==doi(d)
        sysname=a['Система'];branch=a['Ветка'];pr=a['Приоритет'];state='В очереди'
        detail=a['Что проверить'];filepath='';target='Проверка фаз и структуры'
        if branch=='Dmax':
            triples=['-'.join(sorted(t.split('–'))) for t in re.findall(r'[A-Z][a-z]?–[A-Z][a-z]?–[A-Z][a-z]?',sysname)]
            assert triples,sysname
            if i in (8,11,13,14):
                assert set(triples)<=set(mask)
                target='Исключение по истории'
            elif i in (12,82,97,108):
                assert set(triples)<=strict
                target='Контроль принятой тройки'
            else:
                assert not set(triples)&(strict|set(mask)),(i,triples)
                target='Новая тройка не подтверждена'
        if i in reviewed:
            name,r=reviewed[i]
            checks.append([i,d,sysname,target,name,oi,pr,r['reason'],r['locator'],r['url']])
    elif i in done:
        state='Получен PDF'if i==28 else 'Вопрос закрыт по индексированному тексту'
        sysname=before[i]['Система']if i in before else 'Ca–Mg–Pd'
        branch='H15';target='Локальная проверка';pr='';filepath=done[i]['Файл'];detail=done[i]['Проверка']
        assert doi(done[i]['DOI'])==doi(d)
    elif i in archive:
        state='Ранее выведено из очереди';branch='Архив';target='Вне отбора W15';pr=''
        sysname=archive[i][1];filepath='round9/w15/archive.md';detail='Исходное описание сохранено. Возврата в активные запросы нет.'
    else:
        state='PDF пользователя';branch='Dmax';target='Разобрано ранее';pr='';filepath=(A/'sources'/users[doi(d)]).as_posix()
        detail='Хеш оригинала проверен по реестру загрузок.';sysname=''
    status.append([i,d,y['title'],branch,sysname,oi,pr,state,target,y['OpenAIRE'],y['OpenAlex'],y['source'],filepath,detail])
 print('Disposition',collections.Counter(v[7]for v in status),'priorities',collections.Counter(v[6]for v in status),'targets',collections.Counter(v[8]for v in status))
 assert len(checks)==46
 save('Проверка_запросов.csv',['№','DOI','Система','Роль','Группа','Было','Стало','Обоснование','Локатор','Ссылка'],checks,rec,';')
 save('Учёт_112.csv',['№','DOI','Заглавие в Crossref','Ветка','Система в запросе','Приоритет до','Приоритет после','Состояние','Роль','OpenAIRE','OpenAlex','Источник Crossref','Файл или справка','Комментарий'],status,rec,';')

def reserve(rec=False):
 old=csvrows(R/'Резерв.csv',';');prior=csvrows(V/'Ночной_резерв.csv',';')
 seen={key(parse(v['Состав, ат.%']))for v in old};assert len(seen)==len(old)==29
 h=list(csvrows(W/'Резерв_01.csv',';')[0])
 fresh=csvrows(D/'bulk/reserve.csv',';')+csvrows(D/'rare/reserve.csv',';')
 assert len(fresh)==4 and all(list(r)==h for r in fresh)
 allrows=[list(r.values()) for r in prior]+[['15',str(i),'нет',*r.values()]for i,r in enumerate(fresh,2)]
 excluded=set(read(R/'mining/excluded.txt').splitlines())|{'Ag-P-Pt'}|{t['Система']for t in csvrows(V/'Сверка_120.csv',';')}
 z=collections.defaultdict(list);pool=collections.defaultdict(list)
 for step,line,ap,s,c,n,b,u,series,link,loc,*_ in allrows:
    a=parse(c);k=key(a)
    assert s==triple(a) and link and loc and series and s not in excluded and k not in seen
    if step=='15':assert sum(a.values())==100 and not n
    assert sum(map(bool,[n,b,u]))==1 and (not n or F(n.replace(',','.'))>0)
    assert (ap=='да')==(c=='Ta42Ni40Co18')
    seen.add(k);z[s,series].append((n,b,u));pool[s].append((n,b,u,series,step))
 def counts(q):
    return [sum(bool(t[j]) for t in q)for j in range(3)]
 out=[];summary=[]
 for (s,g),q in sorted(z.items()):
    num=[F(v[0].replace(',','.'))for v in q if v[0]]
    pairs=sum(x!=y for x,y in itertools.combinations(num,2))
    assert len(num)<=1 and not pairs
    out.append([s,g,len(q),*counts(q),pairs,'нет'])
 prev=csvrows(V/'Отбор_01–14.csv',';')
 assert {tuple(r.values())for r in prev}<={tuple(map(str,r))for r in out}
 for s in sorted(set(pool)|{v['Система']for v in old}):
    a=pool.get(s,[]);y=[v for v in old if v['Система']==s]
    past=sum(bool(v['Численный Dmax, мм'])for v in y)
    ranges=[counts(v)[0]for (t,k),v in z.items() if t==s]
    total=past+counts(a)[0]
    assert total<5
    summary.append([s,len(y),past,len(a),*counts(a),len(ranges),max(ranges,default=0),sum(v[4]=='15' for v in a),total,'да'if s in excluded else'нет'])
 counts_all=counts([r[5:8]for r in allrows])
 print('Night',len(allrows),len(z),len(pool),counts_all,'with R8',len(seen),len(summary))
 assert len(allrows)==86 and len(z)==57 and len(pool)==43 and counts_all==[13,37,36]
 save('Резерв_15.csv',h,[r.values()for r in fresh],rec,';')
 save('Ночной_резерв.csv',list(prior[0]),allrows,rec,';')
 save('Отбор_01–15.csv',list(prev[0]),out,rec,';')
 save('Предел_по_системам.csv',['Система','Строк R8','Чисел R8','Строк за ночь','Чисел за ночь','Границ за ночь','Размеров за ночь','Серий за ночь','Максимум чисел в серии за ночь','Строк W15','Верхняя оценка числа номиналов с Dmax без разделения серий','Исключена по истории или отдельному решению'],summary,rec,';')
def run(rec=False):
 verify_catalog(rec)
 reserve(rec)
if __name__=='__main__':run('--record'in sys.argv)

