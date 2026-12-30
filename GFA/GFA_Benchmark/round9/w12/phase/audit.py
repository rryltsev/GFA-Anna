"""Offline constraints and provenance checks, independent of the H15 solver."""
from util import *
import pymupdf as pdf
from collections import defaultdict
zdb='https://ld.zdb-services.de/resource/'
kotur='https://www.researchgate.net/publication/258642283_Electrical_properties_of_the_ternary_compounds_on_the_M-M%27-T_MTi_Zr_Hf_M%27Cu_Ag_TAl_Ga_systems'
title='https://www.researchgate.net/publication/388372691_One_Nickel_Too_Many_a_Distorted_HoCoGa5-type_Structure_Motif_and_Topological_Heteroclusters_in_a_Ternary_Ti2-xNi3Ga9_Intermetallic'
ce,cu,pt='Ce-Cu-Ga','Cu-Ga-Hf','B-Ni-Pt'
# One covered structural measurement, and one text-only report. Bounds in the boride
# arise solely from the reported single-crystal standard uncertainty.
sites=[('Pt1','0.07549(2)','1.00'),('Ni1','0.6839(1)','1.00'),('B1','0.2176(8)','1.00'),('B2','0.5293(13)','0.48(9)')]
f='NiBopen.pdf'
with pdf.open(d/f) as doc:
    s='\n'.join(doc[i].get_text() for i in [1,2])
    assert '750 °C for 240 h' in s and 'NiPtB1.48(9)' in s and 'Ni25Pt25B50' in s
    assert 'alloy Pt25Ni25B50 annealed at 750 °C' in s and 'from the sample holder' in s
    for el,z,occ in sites:assert f'{el}\n4e (0,1 4,z) z = {z}\nOcc.\n{occ}' in s
b=sum(4*float(occ.split('(')[0])/4 for el,z,occ in sites if el.startswith("B"))
assert abs(b-1.48)<1e-12
doi='10.1021/acs.inorgchem.4c04399'
save('sites.csv','system phase spacegroup Z atom wyckoff x y z occupancy T_anneal_C h DOI locator URL sha256',
     [[pt,'NiPtB1.48','Imma',4,el,'4e',0,.25,z,occ,750,240,doi,"Table 2 p. 2284",url(f,3),sha(f)] for el,z,occ in sites])
save('reserve.csv','system phase_id formula x1 x2 x3 kind T_anneal_C t_h locator DOI URL local sha256',
     [[pt,'NiPtB2-x',f'B{v:g}NiPt',*frac(f'B{v:g}NiPt',pt).round(12),kind,750,240,'Tables 1–2 pp. 2283–84, Fig. 1',doi,url(f,3),f,sha(f)]
       for v,kind in [(b,'refined_SCXRD'),(1.5,'simplified_same_phase'),(b-.09,'minus_su_not_limit'),(b+.09,'plus_su_not_limit')]]
      +[[cu,'AuCu3','HfCu0.5Ga2.5',*frac('HfCu0.5Ga2.5',cu),'text_only_composition', '', '', 'Kotur, Verbovytskyy, Bauer (2004) p. 75, table row 6, ref. 6','',kotur,'','']])
choSRC=read('Ce_methods.csv')[0]
save('Cho_sites.csv','system type sg_number Z element site x y z occupied locator DOI URL verification',[
    [ce,'NaZn13',226,8,*site,'Table 2, Ce block, before printed p.3075',choSRC['DOI'],choSRC['URL'].split('#')[0]+'#page=3','indexed_text_only']
    for site in [('Ce','8a',.25,.25,.25,1),('Cu','8b',0,0,0,'0.836(9)'),('Cu+Ga','96i',0,'0.17797(4)','0.12153(4)',1)]
])
assert round((8*.836+96)/8,2)==12.84
save('Ce_5.csv','system formula xCe xCu xGa kind DOI locator URL local sha256',
     [[ce,formula,*frac(formula,ce).round(12),'existing_only',data('ce41991_c.json')['message']['DOI'],'Abstract, x=.8/.6',url('ce41991_o.json'),'ce41991_o.json',sha('ce41991_o.json')] for formula in ('CeCu4Ga','CeCu3Ga2')])
# Disentangle structural registry and references that were only considered.
paths=['../../../round6/phases/compositions.csv','../../../round6/phases/structural.csv','../../../round8/phase_points.csv','../../../round8/phase_search/amendments.csv','../../phase/amendments.csv']+sorted(p.as_posix() for p in Path('../..').glob("w*/phase/amendments.csv") if p.parts[-3]<'w12')
old=defaultdict(dict)
coverage=[]
for path in paths:
    values=read(path)
    for k in (ce,cu,pt):
        count=0
        for row in values:
            if set(row['system'].split('-'))!=set(k.split('-')):continue
            f0=row['formula']
            q=frac(f0,k)
            if 'x1' in row and row['system']==k:assert np.allclose([float(row['x'+str(i)]) for i in (1,2,3)],q,atol=1e-10,rtol=0)
            old[k][f0]=q
            count+=1
        coverage.append([path,sha(path),k,count])
assert len(old[ce])==28 and not old[cu] and not old[pt]
save('old_registry.csv','registry sha256 system n_rows',coverage)
hold={r['formula']:frac(r['formula'],ce) for r in read('../../w02/phase/checked.csv')}
pairs=[]
for path in ['Ce_samples.csv','Ce_segment600.csv','Ce_methods.csv','Ce_Nakotte.csv','reserve.csv','Ce_5.csv']:
    for row in read(path):
        system=row['system']
        cols=['x'+e for e in system.split('-')] if system==ce else ['x1','x2','x3']
        p=np.array([float(row[k]) for k in cols])
        assert abs(sum(p)-1.)<2e-12 and min(p)>=0
        f0=row['formula']
        assert np.max(np.abs(frac(f0,system)-p))<1.e-9
        def closest(values):
            if not values:return ('','')
            nearest=min(values,key=lambda k:np.linalg.norm(values[k]-p,ord=1))
            return nearest,round(np.linalg.norm(values[nearest]-p,ord=1)*100,8)
        match,l1=closest(old[system])
        linked,h=closest(hold if system==ce else {})
        pairs.append([path,system,f0,row.get('kind',''),match,l1,l1==0,linked,h,h==0])
assert sum(bool(x[6]) for x in pairs)==7
save('duplicates.csv','file system formula kind nearest_old L1_at_pp exact nearest_w02 L1_w02_at_pp exact_w02',pairs)
for path in [*d.glob('COD_*.csv'),d/'GaHf_REPLACE.csv']:
    assert not [s for s in path.read_text().splitlines() if s and not s.startswith('#')]
save('requests.csv','system priority key bibliography locator URL reason',[
[cu,'1','Markiv79','В. Я. Маркив, Н. М. Белявина. Исследование систем Hf–Ni–Ga и Hf–Cu–Ga. Изв. АН СССР, Металлы, 1979, №3, 232–235','SLUB, DE-14-00, 19 8 01563. UC 1979 № 1–3, uc1.b4312026',zdb+'160571-9','Verify triangle coverage and 5 phases at 800 °C. No DOI verified.'],
['Al-C-La','1','Nasonov88','Насонов, Гузей, Азиева, Соколовская. Вестн. Моск. ун-та. Сер. 2. Химия, 29 (1988), №5, 532–534','DE-1a Zsn 13219, 29 PB 3223. UC 1988, uc1.$b220449',zdb+'241428-4','New holdings, prior request. English translation 43(5), 121–123 probable.'],
['Ir-Ni-Ta','update','Bernard73','Bernard, Kuprina, Burnasheva. Moscow Univ. Chem. Bull. 28(3), 71–73 (1973)','Cornell, v.28 1973, coo.31924055790384','https://babel.hathitrust.org/cgi/pt?id=coo.31924055790384','New locator only. RU issue likely N.S.14=28.'],
[ce,'2','Grin90','Grin et al., J. Less-Common Metals 162(2), 371–377','Abstract, sentence 3','https://doi.org/10.1016/0022-5088(90)90352-K','Check measured limits and anneal conditions, 600 °C, line only.'],
[ce,'2','Cho09','Cho et al., Chem. Mater. 21(14), 3072–3078','Table 2, pp. 3073–3074 and Table 4 p. 3075','https://doi.org/10.1021/cm803297q','Visual confirmation of EDS, ICP and site occupancy. Structure only.'],
[ce,'3','Ce14','Przybylski et al., J. Phys. Chem. Solids 75(12) 1284–88','Material and methods, Crystal structure, Fig. 2','https://doi.org/10.1016/j.jpcs.2014.07.001','Check limits of samples beyond 0.2–1.4, at 800 °C. No evidence for complete section.']])
save('status.csv','system year status T_C locator URL',[
[ce,1987,'partial_Ce_0_to_33.3_at_pct',500,'Verbovytskyy et al. 2012, Table 1 p. 130, Ce, System; ref. 4','https://publications.lnu.edu.ua/chemetal/ejournal11/CMA0216.pdf#page=2'],
[ce,1990,'homogeneity_interval_abstract',600,'Grin90_o.json, description, sentence 3',url('Grin90_o.json')],
[ce,2014,'annealed_single_phase_samples_only',800,'Ce14_2.jpg, Methods + Crystal structure','https://www.sciencedirect.com/science/article/abs/pii/S0022369714001590'],
[ce,2009,'one_structure_table_text_only','','Cho09 Table 4',read('Ce_methods.csv')[0]['URL']],
[ce,1994,'compositions_only','','Ce1993_o.json, description',url('Ce1993_o.json')],
[ce,2014,'CeCu4Ga_PXRD_melt_only','','NIST1.png and NIST2.png, pp. 121109-1,2',url('CeCu4GaNIST.pdf',1)],
[ce,1991,'CeCu4Ga_CeCu3Ga2_compositions_only','','ce41991_o.json, description',url('ce41991_o.json')],
[cu,1979,'isotherm_reported_extent_unverified',800,'Investigation of Hf-Ni-Ga and Hf-Cu-Ga Systems. May 1979, embedded bibliographical abstract',title],
[cu,2004,'structure_only','','Kotur et al. table p.75 row 6',kotur],
[pt,2025,'one_structure_SCXRD',750,'NiBopen.pdf, Table 2, p. 2284',url(f,3)],
['Ni-Pt-Si',2004,'local_equilibria_only','','NiPt04_o.json, description',url('NiPt04_o.json')],
['Al-C-La',1988,'catalogue_only','','MSURuht.json, 1988',zdb+'241428-4'],
['Ir-Ni-Ta',1973,'catalogue_only','','MSU88ht.json, 1973',zdb+'391074-X']])
ok={};bad=[]
for row in [json.loads(l) for l in (d/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()]:
    if not row.get('sha256'):
        bad.append([row['path'],row['status'],row['url']])
        continue
    p=row['path']
    actual='NiB_pmc.pdf.html' if p=='NiB_pmc.pdf' else p
    assert row['sha256']==sha(actual)
    typ='html_landing_not_paper' if actual!=p else row.get('content_type','')
    ok[actual]=[actual,typ,row['url'],row['time'],row['size'],sha(actual)]
save('sources.csv','file kind URL UTC bytes sha256',ok.values())
save('unavailable.csv','name status URL',bad)
assert len(read('search.tsv','\t'))==123
for fn in re.findall(r'\]\(([^)]+)\)',(d/'notes.md').read_text(encoding='utf-8-sig')):
    if '://' not in fn and fn!='manifest.csv':assert (d/fn).is_file(),fn
save('manifest.csv','file bytes sha256',[[p.name,p.stat().st_size,sha(p)] for p in sorted(d.iterdir()) if p.is_file() and p.name!='manifest.csv'])
print('sources',len(ok),'unavailable',len(bad),'coordinates',len(pairs),'prior exact matches',sum(q[6] for q in pairs))
