hh=heading('ДОПОЛНИТЕЛЬНЫЕ ДАННЫЕ К П. 2.3.4')
hh.paragraph_format.page_break_before=True
para('В табл. 2.3.28 приведены результаты для всех вариантов основной и дополнительной схем обучения. Обозначения соответствуют электронным таблицам расчета. Для воспроизведения сопоставления существенны следующие различия между вариантами.')
para('Обозначения plus1–plus3 и minus1–minus3 обозначают контрольные способы ранжирования по содержанию одного из компонентов. В первом случае больший балл имеет сплав с большей атомной долей данного компонента, во втором – с меньшей. Индексы соответствуют порядку символов в обозначении системы в табл. 2.3.18. Вариант major использует наибольшую атомную долю. Обозначения entropy, delta, negHR, negP и B_delta_Hmix соответствуют величинам ~S~, δ, −~H~_{0}, −~P~ и ~B~.')
para('В вариантах PHS с обозначением Gallego направленные теплоты растворения оценивали по модели Миедемы. В вариантах Bhatt использовали атомные радиусы с уточнениями для Al, Cu и Zr, в остальных вариантах Gallego – ковалентные радиусы. Индекс gate соответствует обнулению оценки вне интервала ~S~ от 0,8 до 1,0 для Bhatt и от 0,9 до 1,0 для ковалентных радиусов. Индекс mask обозначает отбор по выполнению совокупности условий. В LMF15_dev оценивали отклонение от условий плотной упаковки, в W14_negHam – величину −~H~_{am}.')
para('В расчетах DU22 обозначение RP88 соответствует случайной проекции вектора состава в пространство размерности 88. В M09_RF16_pruned из обучения дополнительно исключали многокомпонентные сплавы, содержащие пару элементов проверяемой системы. В M12_frac использовали только атомные доли, в вариантах phys и random – характеристики действительных и случайных свойств. Число после обозначения указывает количество свойств. В M12_random в исходном векторе RF заменяли статистики 22 свойств, сохраняя остальные признаки.')
para('Контроль CTRL_CNN100 представляет собой сеть с двумя сверточными слоями, обученную за 100 эпох. В CTRL_S4_RF использовали случайный лес и 30 признаков, построенных по дополнительным материалам к работе '+citeid('M11')+'. Вариант Z22_all допускает обучение на всех диаметрах, Z22_CNN – от 1 мм. В схеме I они совпадают, в схеме II использована 41 и 35 записей соответственно. Индекс clip обозначает замену отрицательных значений нулем. В M10_RF вместо сети использовали контрольный лес. В M11_XGB учтена поправка к прогнозу M11_NN. Вариант Z23_stack объединяет результаты Z23_KNN, Z23_XGB и Z23_DNN.')
ctab(28,'Результаты расчета по схемам I и II. Значения MAE и ~D~(2) приведены в мм, ~C~ и Hit@2 – в процентах')
rows=[['Обозначение','Схема I',None,None,None,'Схема II',None,None,None],[None]+['MAE','~C~','Hit@2','~D~(2)']*2]
order='''H HE H15 W negP B_delta_Hmix delta entropy negHR major plus1 minus1 plus2 minus2 plus3 minus3 Median Random
PHS PHS_Bhatt_Gallego PHS_Bhatt_gate PHS_Gallego PHS_Gallego_gate PHSS_Gallego G20 G20_mask APE_mean APE_cluster LMF15_dev LMF15_mask W14_gamma W14_margin W14_negHam
gamma1 gamma2 gamma3 gamma3_clip X20_RF X21_C X21_R X21_mix
RF RF_base RF_BP RF_BPH RF_BPW RF_BPfixed M12_frac M12_phys5 M12_phys22 M12_random M12_random5 M12_random22
D05_GFA D05_Ward D05_fixed D05_plain DU22_CompVec DU22_Magpie DU22_Oliynyk DU22_RP88 M05_RQGPR M09_RF16 M09_RF16_pruned
D20_single D20_multi M13_CBNN M13_MLP M08_CrabNet M10_DPN M10_RF M11_NN M11_XGB Z22_CNN Z22_all Z22_clip Z23_DNN Z23_KNN Z23_XGB Z23_stack CTRL_CNN100 CTRL_S4_RF'''.split()
assert set(order)==set(strict) and len(order)==82
for k in order:
 row=[k+(' ('+strict[k]['systems']+')' if strict[k]['systems']!='9' else '')]
 for data in [strict,blocked]:
  if k not in data:row.extend(['–']*4);continue
  r=data[k]
  row.extend([fmt(r['mae']),percent(r['C']),percent(r['hit2']),fmt(r['best2'])])
 rows.append(row)
table(rows,[.247]+[.09,.095,.099,.0925]*2,10.5,merges=[(0,0,1,0),(0,1,0,4),(0,5,0,8)],headers=2,padding=23)
note('Если число серий меньше девяти, оно указано в скобках. Для G20 использованы 90 сплавов, для W14_gamma – 104 сплава полных серий, для H15 – 17 сплавов. Прочерк в графе MAE означает отсутствие сопоставимого прогноза диаметра. Четыре прочерка подряд соответствуют отсутствию отдельного расчета в схеме II.')
para('Результаты применения опубликованных весов и дополнительных вариантов приведены в табл. 2.3.29. Для M08_mat2vec использовано предварительно обученное представление элементов. Обозначение M13_author_project_h указывает на замену источника теплот смешения. Для M10 и M11 рассмотрены также варианты с искусственным расширением выборки (mixup и cutmix). Результаты на пяти системах не включали в сравнение на девяти системах.')
ctab(29,'Дополнительные расчеты на доступных составах. Варианты с ранее обученными весами, представлениями элементов и фазовыми данными')
rows=[['Обозначение','Систем','Сплавов','MAE, мм','~C~, %','Hit@2, %','~D~(2), мм']]
for r in sorted([r for r in A if r['variant'] not in ['strict','blocked']],key=lambda r:(r['model_id'],r['variant'])):
 k=r['model_id']+(' (II)' if r['variant']=='diagnostic_blocked' else ' (I)' if r['model_id']=='M08_mat2vec' else '')
 rows.append([k,r['systems'],r['complete_points'],fmt(r['mae']),percent(r['C']),percent(r['hit2']),fmt(r['best2'])])
assert len(rows)==11
table(rows,[.319,.096,.1,.125,.11,.125,.125],10.5,padding=37)
para('Для 166 сочетаний методов и режимов предусмотрено 19 920 записей. В 19 273 случаях получены численные оценки, в 647 указаны причины их отсутствия. На всех четырех этапах расчета совпали экспериментальные данные, разбиения и исходные результаты для ~H~ и ~H~_{15}.',bef=6)
def hlink(t,url,title):
 h=elem('w:hyperlink')
 h.set(qn('r:id'),t.part.relate_to(url,RT.HYPERLINK,is_external=True))
 r=styled(t,title);h.append(r._r);t._p.append(h)
t=para('Электронные материалы к п. 2.3.4 содержат ',together=True)
url='https://github.com/rryltsev/GFA-Anna/'
sha='6b56f4451019793395b32c9f82748e77adf5e15b'
def gh(link,title,tree=False):
 hlink(t,url+('tree' if tree else 'blob')+'/'+sha+'/gfa_r9/'+link,title)
gh('results/labels.csv','составы и измеренные диаметры');rich(t,', ');gh('all_rounds/predictions.csv','индивидуальные прогнозы');rich(t,', ');gh('synthesis/README.md','сводные таблицы');rich(t,' и ');gh('release/README.md','порядок повторения расчета для новых систем');rich(t,'. Данные и программы зафиксированы в ');hlink(t,url+'tree/'+sha+'/gfa_r9','GFA-Anna, раздел gfa_r9, версия 6b56f44');rich(t,'.')
hd=para('ДОПОЛНЕНИЕ К СПИСКУ ЛИТЕРАТУРЫ',0,AJ.CENTER,True,b=True,aft=12)
hd.paragraph_format.page_break_before=True
assert set(refs)==set(refno)
for key in refnew:
 n=refno[key]
 if key=='cn101736209b':
  t=para('['+str(n)+'] '+refs[key].split('CN 101736209 B')[0],0,AJ.JUSTIFY,False,12,line=1.5,aft=6,together=True)
  hlink(t,'https://patents.google.com/patent/CN101736209B/en','CN 101736209 B');rich(t,refs[key].split('CN 101736209 B')[1])
 else:source(n,refs[key],key)
