"""Generate and verify Markdown table bodies from the audited numerical summaries."""
def num(x,n=3,scale=1):
    if x in ('',None):return '—'
    return f'{scale*float(x):.{n}f}'.replace('.',',').replace('-','−')
def pct(x):return num(x,2,100)
def line(*items):return '| '+' | '.join(str(t) for t in items)+' |'
def render(folder,combined,system_rows,counts,filters,check):
    tab={r['model_id']:r for r in combined if r['variant']=='strict'}
    def method(m):
        r=tab[m]
        assert r['systems']==9
        return line({'Random':'Случайная пара','D05_Ward':'Ward 2018','delta':'δ','Median':'Медиана',
                     'negP':'−P','gamma1':'γ₁ Xiong','B_delta_Hmix':'B'}.get(m,m),
                    num(r['mae']),pct(r['C']),pct(r['hit2']),num(r['best2']),num(r['regret2']))
    order='H D05_Ward delta RF negP W B_delta_Hmix Median Random gamma1 X20_RF X21_C DU22_CompVec M05_RQGPR M09_RF16 M13_CBNN APE_cluster D20_multi'.split()
    parts={'methods':[method(m) for m in order],
           'systems':[line(r['system'].replace('-','–'),r['n'],num(r['observed_max'],1),r['n_ge5'],
                           *(num(r[m+'_best2'],2) for m in ('H','D05_Ward','delta','D20_multi','Random'))) for r in system_rows],
           'conditions':[line('Системы' if r['weight']=='system' else 'Источники',
                         {'all_mm':'Все','eligible':'Допущенные','literature':'Литературные'}[r['scope']],r['n'],
                         r['lower_mae_vs_H'],r['better_pair_vs_random'],r['both'],r['all_omissions']) for r in counts],
           'filters':[line({'D05_Ward':'Ward 2018','inner_selected':'Выбор внутри обучения'}.get(r['second'],r['second']),
                          pct(r['H_hit2']),pct(r['random_hit2']),num(r['H_best2_mm']),num(r['random_best2_mm']),
                          num(r['delta_best2_mm'])) for r in filters if r['second'] in ('D05_Ward','RF','inner_selected')]}
    path=folder/'README.md'
    text=path.read_text(encoding='utf8')
    for name,rows in parts.items():
        start='<!-- '+name+' -->'
        end='<!-- /'+name+' -->'
        if text.count(start)!=1 or text.count(end)!=1:raise ValueError(name)
        left,rest=text.split(start)
        body,right=rest.split(end)
        lines='\n'.join(rows)+'\n\n'
        if check:
            if ''.join(s+'\n' for s in body.splitlines()[4:])!=lines:raise ValueError(('table',name))
        else:
            # Do not place HTML comments inside the Markdown table.
            header=body.splitlines()[:4]
            if not header[-1].startswith('|---'):raise ValueError(header)
            text=left+start+'\n'.join(header)+'\n'+lines+end+right
    if not check:path.write_text(text,encoding='utf8',newline='\n')
