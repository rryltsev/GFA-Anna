"""Build source-specific records for W–Co–B and strict-family checks.
Coordinates of compositions, XRD labels, and equilibria remain separate.
"""
from local import *
import pymupdf as fitz
from PIL import Image
r3=Path('../../../round3/phases')
fixed=read('../../w12/B-Co-W_fixed.csv',';')
base={r['Фаза']:np.array([float(r[q]) for q in ('B','Co','W')]) for r in fixed if r['Набор']=='core'}
all18={r['Фаза'] for r in fixed if r['Набор']=='extended'}
assert len(base)==15 and len(all18)==18
assert all(max(abs(p-frac(s,'B-Co-W')))<1.e-12 for s,p in base.items())
def diagram():
    old={Path(r['path']).name:r for r in (json.loads(t) for t in txt(r3/'download.jsonl').splitlines()) if r.get('sha256')}
    diagrams=[('CoWB',2,'Tak',508,'§3 para. 2, ref. 2, p.514', (329,384,541,570),
               [(503,98),(63,870),(945,870)],[(590,413),(594,562),(505,613),(216,706)]),
              ('CoWB2',1,'Bar',204,'Fig. 1, ref. 5, p.207', (333,426,506,569),
               [(475,70),(138,650),(805,649)],[(541,300),(542,417),(473,457),(261,526)])]
    rows=[]; checks=[]
    for pdf,p,name,paper,loc,box,vertices,centres in diagrams:
        f=pdf+'.pdf';path=r3/f
        assert old[f]['sha256']==sha(path)
        with fitz.open(D/path) as doc:
            assert len(doc)==(8 if pdf=='CoWB' else 4)
            pix=doc[p-1].get_pixmap(matrix=fitz.Matrix(5,5),clip=fitz.Rect(box))
            refimage=Image.open(D/(name+'_crop.png'))
            assert pix.samples==refimage.convert('RGB').tobytes()
            if name=='Tak':
                tab=doc[p-1].get_pixmap(matrix=fitz.Matrix(8,8),clip=fitz.Rect(32,562,290,680))
                assert tab.samples==Image.open(D/'Tak_tab.png').convert('RGB').tobytes()
                assert abs((3+1)/3-1.3)<.05 and abs((3+1)/6-1.3)>.5
        rows.append([name,str(path),sha(path),old[f]['url']+f'#page={p}',paper,loc,1273,doi('Has'),name+'_crop.png',5,*box,*[k for v in vertices for k in v]])
        coords=np.vstack([np.array(vertices).T,np.ones(3)])
        for f0,(x,y) in zip(['W3CoB6','W2CoB2','WCoB','W2Co21B6'],centres):
            u=np.linalg.solve(coords,[x,y,1])
            l1=100*sum(abs(base[f0]-u))
            assert l1<4
            alt=(100*sum(abs(frac('W3CoB3','B-Co-W')-u)) if f0=='W3CoB6' else '')
            if alt!='':assert alt>30
            checks.append([name,f0,x,y,*u.round(7),round(l1,5),alt,'label_area_only_liquidus_dashed' if f0=='W2Co21B6' else 'nominal_field_visual_centre'])
    save('reading.csv','key prior_file prior_sha256 URL paper_page locator nominal_K common_parent_DOI image scale x0 y0 x1 y1 B_x B_y Co_x Co_y W_x W_y',rows)
    save('triangles.csv','key formula pixel_x pixel_y xB xCo xW L1_label_pp L1_W3CoB3_pp interpretation',checks)
def a3():
    assert 'etwa 1000' in abstract('Has')
    assert 'Bor-reicher' in abstract('Jed')
    assert 'W2CoB2' in abstract('Rie')
    assert '18%' in abstract('Yb_Horn')
    assert 'no phase' in abstract('Ce_rare') and 'Ce3Ga2' in abstract('Ce_re2')
    assert 'Ce4,8Ga3,2' in abstract('Ce_yat90')
    assert 'metastable Co23B6' in abstract('Co_under')
    # All 12 structural representatives of the old section have an exact COD
    # match in the local sample, except the high-boron label W3CoB6.
    formulas=read("cif_index.csv")
    matches=[]
    for f in sorted(all18-{'B','Co','W'}):
        p=frac(f,'B-Co-W')
        exact=[a for a in formulas if set(form(a['formula']))<={'B','Co','W'} and max(abs(frac(a['formula'],'B-Co-W')-p))<1.e-11]
        assert exact or f=='W3CoB6'
        matches.append([f,'core' if f in base else 'extended',*p.round(12),'|'.join(a['COD'] for a in exact),'|'.join(a['SG'] for a in exact),'nominal_match_not_T' if exact else 'no_match_in_COD_query'])
    save('crosswalk.csv','formula set xB xCo xW COD groups status',matches)
    # Formula consistency check for crystallographic multiplicities.
    points={q['COD']:q for q in read('cif_summary.csv')}
    for code,el in [('1510898',[12,4,12]),('1510989',[4,2,4]),('1511056',[4,4,4]),('1511587',[24,84,8])]:
        assert [float(points[code][k+'_cell']) for k in ('B','Co','W')]==el
    assert [float(points['1524559'][k+'_cell']) for k in ('Cu','Yb')]==[5.38,.82]
    # Representative sites and sensitivity scenarios. No co-inclusion of substitutes.
    coords=[]
    def add(scenario,f,replace,T,condition,role,source,loc,file,pg=None,sys='B-Co-W'):
        p=frac(f,sys)
        if sys=='B-Co-W': prior=base
        else:
            prior={a['formula']:np.array([float(a[k]) for k in ('x1','x2','x3')]) for a in read('../../../round8/phase_points.csv') if a['system']==sys}
        if replace and replace!='YbCu6.5':assert replace in prior,(sys,replace)
        hit='|'.join(x for x,v in prior.items() if max(abs(v-p))<1.e-10)
        q=frac(replace,sys) if replace else None
        diff=round(100*sum(abs(p-q)),7) if q is not None else ''
        coords.append([sys,scenario,f,replace,*p.round(12),T,condition,role,hit,diff,source,loc,file,url(file,pg),sha(file)])
    add('crystal_1969','W3CoB3','W3CoB6','','structural formula alternative; B excess possible','replace_sensitivity',doi('Jed'),'Monatsh. Chem. 100 (1969), 844–850. Abstract and COD 1510898','1510898.cif')
    for f in ['Co90.9W9.1','Co77.5W22.5']:
        add('CoW_1273',f,'WCo3' if f.startswith('Co77') else '',1273,'16 at.% W alloy, annealed 96 h','replace_or_add_edge',doi('CoW05'),'Sato et al., Table 1 and Fig. 2(d), p.1201','CoW05.pdf',3)
    for n,f in enumerate(['W2B3.58','W2B3.60','W2B3.62']):
        add('WB_NPD2023_'+['low','main','high'][n],f,'W2B5','','NPD room temperature; arc-melted','refinement' if n==1 else 'one_su_not_phase_limit',doi('eps'),'Setayandeh et al., Table 3 (PDF p. 6)','epsilon.pdf',6)
    for n,f in enumerate(['W36.2B63.8','W35.9B64.1']):
        add('WB_1500C',f,'W2B5',1773.15,'Fig. 7 at 1500 C, B at.%','B_limit_63.8(1)' if n==0 else 'B_limit_64.1(2)',doi('ep25'),'Çetinkaya et al., Fig. 7, right panel','ep25_fig7_lrg.jpg')
    add('Ce1968','Ce5Ga3','Ce3Ga2','','I4/mcm; not confirmed by other studies','disputed_not_admitted','','Dzyana et al. (1968), 282–284, COD 1524292','1524292.cif',sys='Ce-Cu-Ga')
    add('Ce1990','Ce4.8Ga3.2','Ce3Ga2','','slow cooling from 900 C, not an isotherm','existing_exact',doi('Ce_yat90'),'Jatsenko et al., 160, 229–235, abstract','Ce_yat90_o.json',sys='Ce-Cu-Ga')
    add('CeCu','CeCu','CuCe','','FeB type','existing_exact',doi('CeCu_c'),'Larson & Cromer 1961, 545–546, COD 2310300','2310300.cif',sys='Ce-Cu-Ga')
    add('CeCu36','Ce14Cu50.92','Cu4Ce','','Cu rich, fixed vertices certificate does not apply to deletions','structural_only',doi('Ce_Cu36'),'Allibert et al., pp. 211–214, COD 2020044','2020044.cif',sys='Ce-Cu-Ga')
    add('YbCu65','Yb0.82Cu5.38','YbCu6.5','','rounded site occupancies, not a second phase','composition_variant',doi('Yb_Horn'),'Hornstra & Buschow, 27 (1972) 123–127. COD 1524559','1524559.cif',sys='Cu-Mg-Yb')
    save('scenarios.csv','system scenario formula replaced x1 x2 x3 T_K conditions status old_coordinate change_L1_pp DOI locator file URL sha256',coords)
    q=[('W','12k',12,1.),('B','2a',2,.14),('B','4c',4,.94),('B','12k',12,.99),('B','6g',6,.95)]
    num=sum(n*v for k,s,n,v in q if k=='B')
    assert round(num/6,2)==3.60
    save('epsilon_NPD.csv','element site multiplicity occupancy atoms_cell atoms_per_2W DOI table',[[e,s,m,o,round(m*o,6),round(m*o/6,7),doi('eps'),'3'] for e,s,m,o in q])
    # At 1273 K via Koyama–Hashimoto (1989) eqs. 1–3. Margins only for the
    # named decomposition, no CALPHAD minimization or extrapolation.
    T=1273
    dg3=-66900-7.51*T;dg2=-70700-4.08*T;dg1=-77900+10.51*T
    assert dg3-dg2<0
    save('CoB_1273.csv','T_K Co3B_J_mol Co2B_J_mol CoB_J_mol Co3B_to_Co_plus_Co2B_J_mol DOI source',
        [[T,round(dg3,2),round(dg2,2),round(dg1,2),round(dg2-dg3,2),doi('JCo'),url('JCo.pdf',1)]])
if __name__=='__main__':
    diagram()
    a3()
    print('Reading checked, prior labels and scenarios verified')
