"""Tie each recommendation to a retrievable item. All paths are relative to this folder."""
from review import *
def cards():
    found=[]
    methods={
      61:('corner_only','anneal_600_C','Неполная схема богатого Ho угла'),
      62:('selected_compounds','anneal_unspecified','Целенаправленный синтез подсемейства структур'),
      21:('partial','400_C','0–67 ат.% Cu'),
      51:('selected_compounds','unconfirmed','Два уточнённых состава, соответствие номерам 2008 г. предварительное'),
      52:('metastable','quench_above_650_C','Метастабильное состояние и продукты отжига'),
      104:('likely_full_already_counted','approx_1000_C','Две перерисовки опубликованной изотермы, первичный рисунок требуется'),
      105:('selected_compounds','unconfirmed','Уточнение структуры, нейтрально к полноте схемы')}
    def add(n,kind,asset,locator,url):
        if url.startswith('10.'):url='https://doi.org/'+url
        assert url.startswith('https://')
        found.append([n,P[n]['DOI'],*methods[n],0,kind,locator,url,asset,sha(asset)])
    add(104,'abstract','../../w13/maps/Has_o.json','Заключительная фраза немецкого реферата','10.1007/BF00902597')
    add(104,'reproduction','../../w13/maps/CoWB_2.png','Takagi 1998, с. 508, рис. 1','10.2497/jjspm.45.507')
    add(104,'reproduction','../../w13/maps/CoWB2_1.png','Bartsch 1994, с. 204, рис. 1','https://dl.ndl.go.jp/view/prepareDownload?contentNo=1&itemId=info%3Andljp%2Fpid%2F10472823#page=1')
    add(105,'abstract','../../w13/maps/Jed_o.json','Конец немецкого реферата, только предположение об избытке B','10.1007/BF00900567')
    add(105,'CIF','../../w13/maps/1510898.cif','COD 1510898, формула и позиции атомов','https://www.crystallography.net/cod/1510898.html')
    add(105,'secondary_table','Tak92Tab.png','Takagi 1992, с. 1425, табл. 6, строки 1.5 и 1.3','https://tetsutohagane.net/articles/search/files/78/9/KJ00002718375.pdf#page=4')
    add(61,'abstract','../../phase/agh.html','Аннотация AGH, отжиг 600 °C, Ho6Co2Al','https://badap.agh.edu.pl/publikacja/118743')
    add(61,'figure','../../phase/fig_gr1_lrg.jpg','Рис. 1, только угол Ho','https://ars.els-cdn.com/content/image/1-s2.0-S0925838818318206-gr1_lrg.jpg')
    add(61,'related','R6Co2019_o.json','Аннотация. Сплавы Gd, Tb, Dy, Ho — только структурный прототип с Ga','10.1016/j.intermet.2019.106588')
    add(62,'abstract','agri62.html','AGRIS, аннотация, металлическая подрешётка Y и ряд порошков','https://agris.fao.org/search/en/providers/122535/records/65dfe47d63b8185d9cafd2c9')
    add(62,'thesis_notice','stege19.png','Национальная библиография, с. 35, рубрика 540','https://d-nb.info/1194090303/34#page=35')
    add(62,'thesis_toc','../../w05/phase/stege_inhalt.pdf','Диссертация, §14.1 и C.1','https://d-nb.info/1192052099/04')
    add(21,'abstract','../../w03/phase/denOpenAIRE.json','Аннотация с обозначениями τ1–τ6','10.1016/j.intermet.2008.08.004')
    add(21,'figure','../../w03/phase/den1sm.jpg','Рис. 1','https://ars.els-cdn.com/content/image/1-s2.0-S0966979508001842-gr1.jpg')
    add(51,'abstract','../../w03/phase/kappaOpenAIRE.json','Аннотация, порядок атомов в двух структурах','10.1021/acs.inorgchem.6b01315')
    add(51,'summary','Chin16_o.json','Сопоставление порошковой и монокристаллической дифракции','10.1002/chin.201642009')
    add(51,'CIF','../../w03/phase/ic6b01315_si_001.cif','κ-фаза','10.1021/acs.inorgchem.6b01315.s001')
    add(51,'SI','../../w03/phase/supp2b.pdf','С. S2, табл. S1, не путать с κ-фазой','10.1021/acs.inorgchem.6b01315.s002')
    add(52,'abstract','../../w06/phase/mit06ja.json','Авторская аннотация','https://cir.nii.ac.jp/crid/1363107371261619840')
    add(52,'prior_conference','../../w06/phase/mit03full_ja.png','Сообщение 31aZC-10, с. 773','10.11316/jpsgaiyo.58.1.4.0_773_4')
    add(52,'prior_conference','../../w06/phase/mit04full_ja.png','Сообщение 14aWA-6, с. 713','10.11316/jpsgaiyo.59.2.4.0_713_4')
    assert set(x[0] for x in found)==set(P)
    save('evidence.csv','no doi scope T_role conclusion new_full_section type locator url asset sha256',found)
    print('Evidence links',len(found))
if __name__=='__main__':cards()
