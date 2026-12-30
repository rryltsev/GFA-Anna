"""Offline audit. Default verifies byte-for-byte. Pass --save to regenerate own CSV files only."""
from review import *
from archive import records
from collections import Counter
def oa(i):return obj(f'oaire_{i}.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']
def desc(i):return strip(oa(i)['description']['$'])
def downloads():
    data=[]
    for f in sorted(P().glob('*.meta.json')):
        m=obj(f)
        assert f.name==m['name']+'.meta.json'
        if m.get('sha256'):
            assert sha(m['name'])==m['sha256']
            if m['name'].endswith('.pdf'):
                with fitz.open(m['name'])as d:assert len(d)==m['pages']
        else:assert m['error']
        data.append([m.get(k,'')for k in ('name','source','status','error','size','pages','sha256','time')])
    save('downloads.csv','name,source,http,error,bytes,pages,sha256,timeUTC',data)
    print('public URLs with sidecars',len(data),'successful',sum(1 for r in data if r[-2]))
    cn,yrs=records()
    assert len(cn)==449 and len(yrs)==20
    save('EX4.csv','file,detail,title,public_link',cn+yrs)
    assert sha('EX4_Dy_link.pdf')==sha('EX4_293.pdf')
def lookup():
    fixed=rows('../start/Очередь_09.csv',';')
    q=rows('queue_in.csv')
    assert q==[r for r in fixed if r['Ветка']=='Dmax' and re.search('Ce|Er|Gd|Sm|Y|Tb|Ho|Nd|Pr|Lu|Tm|La|Yb|Sc',r['Система'])]
    rows_=[]
    for k in q:
        i=k['№'];oa1=oa(i)
        s2=P('s2_'+i+'.json')
        datacite=P('dc_'+i+'.json')
        def fail(f):
            meta=P(f.name+'.meta.json')
            return obj(meta)['error'] if meta.exists()else 'Not requested after HTTP 429'
        t=s2.is_file()
        if t:
            content=obj(s2)['openAccessPdf']
            assert content['url']=='' and content['status']=='CLOSED'
        status=oa1['bestaccessright']['@classid']
        title=oa1['title']
        title=title[0]if isinstance(title,list) else title
        title=strip(title['$'])
        check='Реферат указывает на другой сплав Zr–Nb–Cu–Ni–Al–Lu'if i=='65'else'Вместо реферата библиография' if i=='106'else ''
        if i=='65':assert 'Zr0.58Nb0.03Cu0.16Ni0.13Al0.10' in desc(i)
        if i=='106':assert 'SCMAF' in desc(i)
        if datacite.is_file():assert not obj(datacite)['meta']['total']
        rows_.append([i,k['DOI'],title,status,len(desc(i)) if oa1.get('description') and isinstance(oa1.get('description'),dict) else '',check,
            'CLOSED' if t else fail(s2),0 if datacite.is_file()else fail(datacite),'oaire_'+i+'.json'])
    save('status.csv','no,doi,OpenAIRE_title,access,description_length,warning,S2,DataCite_related_count,OpenAIRE_file',rows_)
    print('OpenAIRE',Counter(r[3]for r in rows_),'Semantic Scholar',Counter(r[6] for r in rows_),'DataCite',Counter(r[7]for r in rows_))
    assert 'at least 10' in desc(108) and '6 ≤' in desc(108)
    assert 'liquid fragility' in desc(97)
    assert 'at least 20' in desc(82)
def comparisons():
    a,b,old=mask()
    sm17=desc(17)
    raw=re.findall(r'Sm\s*(\d+)\s*Al\s*(\d+)\s*Co\s*(\d+)',sm17)
    items=list(dict.fromkeys('Sm'+x+'Al'+y+'Co'+z for x,y,z in raw))
    assert items==['Sm50Al25Co25','Sm52Al24Co24','Sm54Al23Co23','Sm56Al22Co22']and '3 mm' in sm17 and 'suction-casting' in sm17
    assert [norm(f)in old for f in items]==[True]*3+[False]
    assert '579 and 640' in sm17
    save('Wu17_crosswalk.csv','formula,sample_mm,prior_R8_W14,reference,doi',[[f,3,int(norm(f)in old),ref,'10.1016/S1005-8850(07)60108-X']for f,ref in zip(items,['R8 + Wu MSF','W07 Liu','W07 Liu',''])])
    fan=desc(88)
    assert 'Sm 70 Fe 20 Al 10' in fan and '3 mm×50 mm' in fan and 'mixture of amorphous and crystalline' in fan
    assert norm('Sm70Fe20Al10')not in old
    assert P('../../w13/independent/Fan_gr2.png').is_file()
    li={r['Состав, ат.%']:r['Численный Dmax, мм']for r in rows(w14/'Ночной_резерв.csv',';') if r['Серия']=='Li2008_Cu_suction_XRD'}
    assert li['Pr55Al25Co20']=='5' and li['Nd55Al25Co20']=='2'
    assert 'Only Sm' in desc(90)and 'Gd' in desc(90)and '2 mm' in desc(90)
    save('Guo90_repeat.csv','formula,Guo_sample_mm,Guo_Fig1_order,Guo_XRD,Li_Dc_mm,Guo_DOI,Li_DOI',[
        [f,2,j,'peaks',li[f],'10.1016/j.scriptamat.2006.08.021','10.1016/j.jnoncrysol.2007.08.022']
        for j,f in enumerate(['Pr55Al25Co20','Nd55Al25Co20'],2)])
    assert P('../../w11/lanthanides/Frag_gr1.jpg').is_file()
def ce_controls():
    path=w14/'rare'
    sources=[r for r in rows(path/'sources_rechecked.csv')if r['source_code']=='4691' and r['system']=='Ce-Cu-Ga']
    fig={r['formula']:r for r in rows(path/'Ce_fig3a.csv')}
    rev={r['formula']:r for r in rows(path/'Ce_review.csv')}
    assert len(fig)==8 and len(rev)==9 and len(sources)==5
    assert all(fig[f]['Dmm']==rev[f]['Dmm'] for f in fig)
    data=[]
    for s in sources:
        f=s['formula'];a=rev[f]
        assert s['Tg']!=a['Tg_K'] and s['Tx']!=a['Tx_calculated_K']
        assert int(a['Tg_K'])+int(a['delta_Tx_K'])==int(a['Tx_calculated_K'])
        assert s['reference_readback']=='XLSX B39:B50 = 10.1063/1.4996269'
        data.append([f,fig[f]['Dmm'],fig[f]['larger_in_Fig1'],a['Dmm'],a['Tg_K'],a['delta_Tx_K'],a['Tx_calculated_K'],s['row'],s['D_secondary'],s['Tg'],s['Tx'],s['Tl']])
    assert [r[0]for r in data if r[1]!=r[8]]==['Ce70Ga15Cu15']
    assert all(r['reference_resolved']=='29'for r in rows(path/'word_merges.csv')if r['row']=='622')
    save('Ce108_97.csv','formula,Xu_fig3a_Dmm,Xu_fig1_larger,review_Dmm,review_Tg_K,review_dTx_K,review_calculated_Tx_K,4691row,4691_Dmm,4691_Tg_K,4691_Tx_K,4691_Tl_K',data)
def archive_check():
    tab="""66|10.1063/1.4952421|PDF с. 2, 5|RE55Co20Al25. Указано 1 или 2 мм, нет однозначной связи размера с каждым составом.
194|10.1088/0953-8984/23/14/142202|Рис. 1|La70Ni15Al15, образец 2 мм, маска.
247|10.1007/s11433-008-0053-2|С. 338–339, 343–344|Fe30Gd60Al10 стержни 1 и 2 мм. Для Fe15Gd70Al15 ленты.
256|10.1063/1.2766656|Реферат|Ряд (CexLa100−x)68Al10Cu20Co2. Не менее четырёх компонентов.
259|10.1103/PhysRevB.75.172201|PDF с. 1|Ce65Al10Cu20Co5. Четыре элемента.
275|10.1063/1.2338770|Реферат и номиналы|Gd53Al24Co20Zr3 и Gd33Er22Al25Co20. Четыре элемента.
284|10.1016/j.actamat.2006.02.044|Табл. 1 и рис. 1|Ce–Al–Cu, Ce–Al–Ni и Ce–Al–Co в маске. Иные добавки меняют число компонентов.
289|10.1063/1.2196231|PDF с. 1|Ce68Al10Cu20Fe2. Четыре элемента.
293|10.1016/j.scriptamat.2005.07.036|PDF с. 1–2, табл. 1|Ссылка в строке Er и Ce фактически ведёт на Dy–Y–Al–Co. Идентично EX4_Dy_link.pdf.
review1|10.1002/adma.200901053|Табл. 1–2|Обзор. Составы, магнитные характеристики. Диаметр выводить из напряжённости поля нельзя.
review2|10.1016/j.jnoncrysol.2009.02.006|С. 760, табл. 2|Обзор. Tm55Al25Co20 ≥3 и Nd55Al25Co22 с суммой 102. Не добавляет первичной серии."""
    out=[]
    for line in tab.splitlines():
        n,doi,loc,note=line.split('|')
        f='EX4'+('' if n.startswith('review')else '_')+n+'.pdf'
        with fitz.open(f)as d:assert doi.lower()in (' '.join(p.get_text()for p in list(d)[:2])).lower()
        out.append([f,doi,loc,note,obj(f+'.meta.json')['source']])
    save('archive_screen.csv','file,doi,locator,decision,url',out)
    assert {'Al-La-Ni','Al-Ce-Ni','Al-Ce-Co','Al-Ce-Cu','Al-Co-Gd','Al-Gd-Ni'}<=mask()[0]
def supporting():
    evidence=['Wu16_index.json','queue_in.csv','search.json','EX4_247_3.png','EX4_247_6.png',
        'EX4_247_7.png','EX4_247_8.png','EX4review2_2.png','../start/Очередь_09.csv',
        '../../w07/rare/family_37443050.csv','../../w11/lanthanides/Frag_gr1.jpg',
        '../../w13/independent/Fan_gr2.png','../../w12/leads.csv',
        '../../w14/Ночной_резерв.csv','../../w14/Резерв_14.csv',
        '../../w14/rare/sources_rechecked.csv','../../w14/rare/Ce_fig3a.csv',
        '../../w14/rare/Ce_review.csv','../../w14/rare/word_merges.csv',
        '../../../round8/mining/excluded.txt','../../../round8/observations.csv',
        '../../../round8/light/excluded.csv','../../../round8/Резерв.csv']
    assert len(obj('search.json'))==62 and sum(len(k['queries']) for k in obj('search.json'))==175
    save('evidence.csv','local_file,sha256',[[n,sha(n)]for n in evidence])
    for z in re.findall(r'\]\((.*?)\)',text('notes.md')):assert z.startswith('https://') or P(z).is_file(),z
if __name__=='__main__':
    downloads();report();pr();lookup();comparisons();ce_controls();archive_check();outputs()
    supporting()
    print('OK')
