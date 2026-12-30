"""Separate structural registry. Only rows assembled from the same published inventory count."""
from assemble import *
main_n=len(phases)
base_n=len(allow)
hb='https://books.google.com/books?id=DSp1BgAAQBAJ'
def bb(sys,fs,doi,note=''):
 url='https://data.orchid-project.org/phases/pages/'+sys.upper()+'.html'
 assert (D/(sys.upper()+'.html')).exists()
 add(fs,'ORCHID phase registry 2026, '+sys+' / '+doi,url,'По указанной в реестре бинарной оценке. '+note,kind='binary_review')
def ternary(sys,raw,remark):
 for x in raw.split():
  f,ref=x.split('@')
  assert sy(f)==sys,(f,sys)
  add(f,'Villars, Cenzual & Gladyshevskii 2015, ISBN 978-3-11-031113-6, '+sys+' #'+ref,hb,'Структурный справочник. Координата соединения или состава замещения. Статус на равновесном сечении не установлен.',kind='structural_handbook')
 admit(sys,'structural_only','Villars et al. 2015, '+sys,remark)
bb('Al-Ho','Al2Ho3 Al3Ho AlHo AlHo2 Al2Ho','10.1016/S0966-9795(03)00151-1','Подтверждается перечнем в S0925838810020608. C15 соответствует Al2Ho. Сообщение о возможной Al17Ho2 вне принятой оценки.')
bb('Co-Ho','Co17Ho2 Co2Ho Co3Ho Co3Ho4 Co5.5Ho Co7Ho12 Co7Ho2 CoHo3','10.1016/j.jallcom.2008.10.062','Для фазы CO5HO_D2D (needs_review) принят документированный авторский состав Co5.5Ho, совпадающий с расчётной долей Ho 0.15385.')
ternary('Al-Co-Ho','HoCoAl@7537 HoCo0.3Al1.7@7537 Ho2Co14Al3@17118 Ho2Co2Al@40993 Ho2Co3Al9@38877','Пять позиций, включая замещения в фазе Лавеса и типе Th2Ni17. Отдельное исследование Ho36Co48Al16 характеризует лишь одну плавку.')
bb('B-Er','ErB2 ErB4 ErB12 ErB66','10.1016/j.jallcom.2011.08.014')
bb('Co-Er','Co17Er2 Co2Er Co3Er Co5Er Co7Er12 Co7Er2 CoEr3','10.1016/j.jallcom.2008.11.110')
ternary('B-Co-Er','ErCoB4@11028 ErCo12B6@22490 ErCo2B0.07@58827 ErCo2B2@20234 ErCo3B2@7662 ErCo4B@20271 ErCo4B4@26059 Er2Co7B3@8545 Er3Co11B4@30445 Er4CoB13@24679 Er5Co2B6@23385','11 координат, включая ErCo2 со слабым внедрением B. В бюллетене не установлено совместное равновесие всех координат.')
add('AgMg3 AgMg4 AgMg Ag3Mg','CompuTherm, Mg-Ag binary, invariant reactions','https://computherm.com/mg-ag','Номиналы по именам фаз в реакциях. Альтернативы Ag2Mg5 и Mg-богатые решения в иных оценках не смешиваются с этой диаграммой.',kind='binary_review')
bb('Ag-Y','Ag2Y Ag51Y14 AgY','10.1016/j.jallcom.2008.09.053')
bb('Mg-Y','Mg2Y Mg24Y5 MgY','10.1016/j.calphad.2006.10.004')
ternary('Ag-Mg-Y','MgAgY@28736','Особенно неполная модель. После 2015 г. в части Y <50 ат.% по 10.1016/j.jallcom.2023.169312 сообщены ещё четыре фазы. Применять только как срез знаний 2015 года.')
bb('Ag-Ca','Ag2Ca Ag3Ca5 Ag7Ca2 Ag9Ca2 AgCa AgCa3','10.1016/j.jallcom.2014.05.141')
ternary('Ag-Ca-Mg','CaMgAg@40421 Ca0.94Mg0.46Ag1.60@40421 Ca4MgAg0.948@59572','Особенно неполная модель. Последующая работа 10.1007/s11669-021-00926-5 сообщает новые P1–P4. До выяснения координаты P3 вне проверки равновесных фаз.')
bb('Mg-Yb','Mg2Yb','10.1016/j.jallcom.2005.11.060')
bb('Ag-Yb','Ag2Yb Ag2Yb3 Ag3Yb5 Ag7Yb2 Ag9Yb2 AgYb','10.1016/j.jallcom.2006.11.022','Полиморфы AgYb объединены.')
ternary('Ag-Mg-Yb','MgAgYb@40421 MgAgYb4@59572','Справочник содержит две структурные координаты. Наличие равновесия с другими соединениями при кристаллизации не доказано.')
bb('Cu-Yb','Cu2Yb Cu5Yb Cu7Yb2 Cu9Yb2 CuYb','10.1016/j.calphad.2006.11.003')
ternary('Cu-Mg-Yb','MgCuYb4@50354 MgCu4Yb@50354 Mg0.02Cu0.98Yb@50354 Mg0.76Cu2Yb0.24@50354 Mg1.997Cu0.003Yb@50354 Mg2Cu9Yb@47042 Mg4Cu7Yb23@50354','Семь позиций. Три из них близки к бинарным фазам либо являются примерами замещения. Возможна чувствительность к почти совпадающим точкам.')
bb('Cu-Ga','Cu9Ga4 Cu0.778Ga0.222 CuGa2','10.1016/j.calphad.2008.03.006','γ0–γ3 сведены к одной номинальной Cu9Ga4 по прямому описанию авторов. ζ′ имеет собственную стехиометрию.')
bb('Ga-Zr','Ga2Zr Ga2Zr3 Ga3Zr Ga3Zr2 Ga3Zr5 Ga4Zr5 Ga5Zr3 GaZr GaZr2','10.1016/j.jallcom.2013.10.199')
ternary('Cu-Ga-Zr','CuZrGa@3519 Cu0.5ZrGa1.5@12316 Cu0.6ZrGa2.4@8534 Cu1.15ZrGa0.85@15109 Cu12.9Zr6Ga10.1@8534','Пять позиций, включая варианты замещения. Номиналы Cu–Zr сохранены из исходного проекта.')
bb('Ce-Ga','Ce3Ga Ce3Ga2 CeGa CeGa2 CeGa6','10.1007/s11669-013-0261-y')
ternary('Ce-Cu-Ga','CuCeGa3@27499 CuCe2Ga12@50183 Cu0.5CeGa1.5@15114 Cu0.6CeGa6@40727 Cu0.8CeGa1.2@15114 Cu1.5CeGa2.5@17921 Cu3CeGa2@30443 Cu4CeGa@21383 Cu6.80CeGa6.04@52014','Девять составов, в том числе нестехиометрические. В Ce-богатой области самостоятельная полнота не доказана.')
write('structural.csv',phases)
write('structural_allowlist.csv',allow[base_n:])
write('structural_compositions.csv',comp+[dict(**r,at_percent=json.dumps(atoms(r['formula'])),origin='structural_only') for r in phases[main_n:]])
assert load(D/'structural.csv')[:main_n]==load(D/'phases.csv')
print('added structurally',len(allow)-base_n,'systems,',len(phases)-main_n,'coordinates')

