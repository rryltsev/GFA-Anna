"""Two visual readings, one of the table and one of the XRD panel. No model results."""
from audit import *
def patent():
    asset='CN102534434A.pdf'
    meta=obj(asset+'.meta.json')
    assert digest(asset)==meta['sha256']=='7116ad9c75aadddb7a3909e444efaf02dd62f2f4e6439df95aa1a27f7bc6f6eb'
    table=[
        ('Ce70Ga8.5Cu21.5',362,417,641,649,55,14),
        ('Ce70Ga4Cu26',350,395,638,703,45,4),
        ('Ce70Ga6Cu24',352,399,641,650,47,10),
        ('Ce70Ga8Cu22',359,419,639,649,60,10),
        ('Ce70Ga10Cu20',367,425,642,685,58,10),
        ('Ce70Ga11Cu19',375,422,642,651,47,8),
        ('Ce70Ga12Cu18',386,418,649,659,32,8),
        ('Ce70Ga13Cu17',381,419,646,681,38,3),
        ('Ce70Ga15Cu15',389,418,648,666,29,2)]
    xrd7=[(4,26,4),(6,24,10),(8,22,10),(10,20,10),(11,19,8),(12,18,4),(13,17,3),(15,15,2)]
    extra={1:'§0033 указывает нагрев выше Tg и формование. §0034 обсуждает литое состояние. §0035 кристалличность ниже 0,5%. В обзоре 12, в таблице патента 14 мм. Сам рис. 6 не содержит подписи размера.',
           2:'У Xu при 4 мм пики, в патенте гало. У Xu и в обзоре 3 мм.',
           7:'Кривая для 4 мм, табличный размер 8 мм этой кривой не доказан.',
           8:'В таблице обзора ΔTx=28 K при тех же Tg и D.',
           9:'В таблице обзора ΔTx=28 K при тех же Tg и D. Поздние приложения со ссылкой на Zhao дают 3 мм.'}
    result=[]
    for j,(f,tg,tx,tm,tl,dt,mm)in enumerate(table,1):
        assert tx-tg==dt and tg<tx<tm<tl
        k=formula(f);assert k['Ce']==70
        if j==1:
            xrd='';loc='рис. 6, без размера, см. §§0033–35, рис. 1'
        else:
            g,c,xrd=xrd7[j-2];assert k['Ga']==g and k['Cu']==c
            loc=f'рис. 7, кривая {j-1} сверху'
        result.append(['Ce-Cu-Ga',f,j,mm,tg,tx,tm,tl,dt,xrd,meta['source']+'#page=6',
          f'CN102534434A, с. 6, табл. 1, §0039, пример {j}, сноски §§0041–42. С. 11, {loc}.',
          'CN102534434A_6.png','CN102534434A_11.png',extra.get(j,'')])
    savecheck('Ce_patent.csv','system,formula,example,Dmm,Tg_K,Tx_K,Tm_K,Tl_K,delta_Tx_K,diameter_on_XRD_mm,url,locator,asset,XRD_asset,comment',result)
    assert digest(base/'expansion/rare'/asset)==meta['sha256']
    first=rows(base/'expansion/rare/patent.tsv','\t')
    assert len(first)==9
    for original,new in zip(first,result):
        assert [original[x] for x in ['formula','Dmm','Tg','Tx','Tl']]==[str(new[i]) for i in (1,3,4,5,7)]
        assert original['location']=='T1.'+str(new[2])
    rev={r['formula']:r for r in rows('Ce_review.csv')}
    assert set(rev)==set(r[1]for r in result)
    for row in result:
        _,f,j,mm,tg,tx,tm,tl,dt,xrd,*_=row
        assert (mm!=int(rev[f]['Dmm']))==(j in (1,2))
        assert (tg!=int(rev[f]['Tg_K']))==(j==1)
        assert (dt!=int(rev[f]['delta_Tx_K']))==(j in (1,8,9))
        assert (xrd!=''and mm!=xrd)==(j==7)
    print('CN102534434A: 9 records, 8 labelled curves. D vs review differs at Ga=4 and 8.5. XRD label at Ga=12 differs from Table 1.')
if __name__=='__main__':patent()
