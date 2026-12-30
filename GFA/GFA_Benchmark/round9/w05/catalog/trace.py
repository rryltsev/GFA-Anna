"""Link duplicated entries without treating compilations as independent experiments."""
from round9.w05.catalog.screen import *
from itertools import permutations
import io
def trace():
    t=pd.read_csv(D.parent/'light/PolyU_after762.csv')
    t=t[['system','formula','secondary_mm','Tg_K','Tx_K','Tl_K','print_page','row','D08_row_mm','D20_row_mm','D12W_row_mm']]
    md=pd.read_csv(D/'CTT_Dataset.csv');md['Mendeley_row']=md.index+2
    t=t.merge(md,left_on='formula',right_on='Alloy',validate='1:1')
    m=pd.read_csv(D/'mendeley_bmg.csv').set_index('Alloy Formula')
    assert len(t)==8 and np.array_equal(t[['secondary_mm','Tg_K','Tx_K','Tl_K']].values,t[['Dmax (mm)','Tg (K)','Tx (K)','Tl (K)']].values)
    assert np.array_equal(t.secondary_mm,m.loc[t.formula,'Dmax'])
    for k in ['D08_row_mm','D20_row_mm']:assert np.array_equal(t.secondary_mm,t[k].str.split('=').str[-1].astype(float))
    emit('poly_matches.csv',t)
    n=pd.read_csv(D/'schultz.csv')
    stock=pd.read_csv('data/bulk.csv',low_memory=False).dropna(subset=['Tg','Tx','Tl','low'])
    def index(v):return tuple(sorted((k,round(w,7))for k,w in v.items()if w>0))
    src={(index(json.loads(r.composition)),r.low,r.Tg,r.Tx,r.Tl)for r in stock.itertuples()}
    perm=[]
    for a,b,c in permutations(['tg','tx','tl']):
        q=[(index(parse(r.composition.replace(' ',''))),r.dmax,getattr(r,a),getattr(r,b),getattr(r,c)) in src for r in n.itertuples()]
        perm.append([a,b,c,sum(q),len(q)])
    assert perm[0][3]==0 and [x[3] for x in perm if x[:3]==['tx','tl','tg']]==[700]
    emit('temperature_order.csv',pd.DataFrame(perm,columns=['Tg','Tx','Tl','matches','total']))
    with zipfile.ZipFile(D/'rc29125236.zip')as f:
        b=openpyxl.load_workbook(io.BytesIO(f.read('datasets/BMG_master - V2.xlsx')),read_only=True,data_only=True)
        assert b['BMG_v1.0.csv'].max_row==607 and b['Sheet2'].max_row==8416
        entries=[]
        for i,r in enumerate(b['Sheet1'].values,1):
            if isinstance(r[0],str)and len(set(re.findall('[A-Z][a-z]?',r[0])))==3:
                s=system(r[0]);assert s in blocked
                entries.append([i,r[0],r[1],s])
        b.close()
    assert len(entries)==6
    emit('rc_Sheet1.csv',pd.DataFrame(entries,columns=['row','formula','dmax','system']))
    print('8/8 PolyU identical CTT tuples, Sheet1 auxiliary triples 6, permutations',perm)
if __name__=='__main__':trace()
