"""Read the review, not R8, to derive the review table. Run with -B; output checked unless --save is given."""
from audit import *
def review():
    fn="CeReviewCN2.pdf"
    metadata=obj(fn+".meta.json")
    assert digest(fn)==metadata["sha256"]=="b60ec83e6d5196546d22e907c4b6dfe4e13a27ab97d5e616f7b25b6070a3e64d"
    doi="10.7498/aps.66.176411"
    cm=obj("CeReview_doi.json")['message']
    assert cm['DOI']==doi
    assert any(x.get('DOI')==ce_doi and "Xu B C" in x["unstructured"]for x in cm['reference'])
    # Read non-header rows on the right, independently of manually transcribed values.
    manual=[(4,3,350,45),(6,10,352,47),(8,10,359,60),(10,10,367,58),(11,8,375,47),
            (12,8,386,32),(13,3,381,28),(15,2,389,28),(8.5,12,360,59)]
    with fitz.open(fn) as d:
        info=[' '.join(d[j].get_text().split())for j in (4,5,11)]
        assert '尺寸Dc 从2 到10 mm' in info[0] and 'Ce-Ga-Cu [52]' in info[1]
        assert '[52] Xu B C, Xue R J, Zhang B 2013 Intermetallics 32 1' in info[2]
        assert [s.split()[-1]for s in info]==['176411-4','176411-5','176411-11']
        links=[r for r in d[11].get_links()if r.get("uri","").lower().endswith(ce_doi)]
        assert any(395<z["from"][1]<410 and z["from"][0]<280 for z in links)
        page=d[5];words=page.get_text('words')
        cols=[s for s in words if 300<s[0]<400 and s[4].startswith('Ce70Ga')]
        assert len(cols)==9
        tab=[]
        for row,(token,values) in enumerate(zip(cols,manual),7):
            formula_str=token[4]
            line=[u[4]for u in words if abs(u[1]-token[1])<0.8 and u[0]>300]
            ga,mm,tg,diff=values
            assert compose(['Ce','Ga','Cu'],[70,ga,30-ga])==formula_str
            assert line==[formula_str,str(mm),str(tg),str(diff)]
            assert 100==sum(formula(formula_str).values())
            status='Восемь точек Xu, повтор в обзоре'if ga!=8.5 else 'Дополнительная строка обзора, вне диапазона 2–10 мм в тексте. На рис. 3a Xu маркера нет. См. W09, диссертация, статус sample'
            loc=f'PDF с. 6, печ. 176411-5, табл. 1, правая половина, строка {row} без заголовка. [52] на PDF с. 12, печ. 176411-11'
            tab.append(['Ce-Cu-Ga',formula_str,mm,tg,diff,tg+diff,doi,metadata['source']+'#page=6',loc,'CeReviewCN2_6.png',52,ce_doi,status])
    savecheck('Ce_review.csv','system,formula,Dmm,Tg_K,delta_Tx_K,Tx_calculated_K,doi,url,locator,asset,reference,group_reference_doi,comment',tab)
    # Agreement is tested only after extraction. The ninth row is kept outside R8.
    old={z['formula']:int(z['Dmm'])for z in rows('readings.csv')if z['system']=='Ce-Cu-Ga'}
    assert old=={v[1]:v[2]for v in tab[:-1]}
    assert tab[-1][1] not in old
    w09=rows(base/'round9/w09/method/extra.csv')
    assert any(z['formula']==tab[-1][1] and int(z['Dmm'])==tab[-1][2] and z['kind']=='sample' for z in w09)
    print('Review: 9 records with D, Tg, delta_Tx; 8/8 D match Xu, + Ga8.5 separately. Ref [52] text and PDF hyperlink verified.')
if __name__=='__main__':review()
