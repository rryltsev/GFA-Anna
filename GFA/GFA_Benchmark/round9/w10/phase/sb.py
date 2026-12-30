"""The 1070 K subset of Lomnytska and Berezovets (2005). Explicitly marked OCR-dependent."""
from support import *
s='Nb-Ni-Sb'
url='https://www.lookchem.com/FreePDFArticle_12035-52-8_8433730.htm'
doi='10.1007/s10789-005-0281-z'
pub='https://doi.org/'+doi
# Values transcribed into normalized formulas from Inorganic Materials 41 p.1167 Table 1, publisher translation.
# Not all listed compositions are phase boundaries. Do not fill in the missing part of Fig.1 with 870 K data.
trans=[
 ('(Nb)','Nb','Nb0.96Ni0.02Sb0.02','sample','bcc terminal, isolated observed sample'),
 ('mu','Nb1.12Ni0.88','Nb1.06Ni0.94','range','W6Fe7. Label NbNi and text Nb6Ni7. Use explicit entries.'),
 ('NbNi3','NbNi3','','nominal','TiAl3 type'),
 ('(Ni)','Ni','Ni0.94Nb0.06','sample','fcc terminal, reference and binary'),
 ('(Ni)','Ni0.93Nb0.05Sb0.02','Ni0.93Nb0.02Sb0.05','samples','fcc terminal, two ternary measurements'),
 ('(Ni)','Ni0.9Sb0.1','','sample','fcc terminal, binary'),
 ('Ni5Sb2','Ni5Sb2','Ni5.1Sb1.9','conflict','reported range, disputed by later phase diagrams'),
 ('NiSb','Ni1.12Sb0.88','Ni0.94Sb1.06','range','NiAs, confirmed in p.1166 text'),
 ('Nb3Sb','Nb3Sb','Nb3.1Sb0.9','range','Cr3Si'),
 ('Nb5Sb4','Nb5Sb4','','nominal','Ti5Te4'),
 ('NbSb2','NbSb2','','nominal','OsGe2. Single-crystal confirmation in Table 4.'),
 ('X','Nb28Ni33.5Sb12.5','','single_reference','Pnnm. Span at constant Sb <=2 mol% per authors, no defensible ends.'),
 ('(Sb)','Sb','','exclude_1070','870 K context, not applicable at 1070 K')]
assert doi.lower()==data('NbSb_05_c.json')['message']['DOI'].lower()
assert 'Nb28Ni33.5Sb12.5' in ''.join((d/'NbSb_05_o.json').read_text(encoding='utf-8').split())
assert '33.5(2)' in (d/'X01_o.json').read_text(encoding='utf-8')
save('sb_table1.csv','phase first second kind caution DOI public_index metadata_sha256',
    [[*r,doi,url,digest('NbSb_05_c.json')] for r in trans])
groups=[]
samples=[]
for phase,f1,f2,k,warning in trans:
    if k.startswith('exclude'):continue
    if phase in ('(Nb)','(Ni)'):
        for f in [f1,f2]:
            if not f:continue
            if f in ('Nb','Ni'):
                samples.append((1070,f,f,'vertex','sb_table1.csv','p.1167 Tab.1, reference element',url))
            else:
                samples.append((1070,phase+'_'+f,f,'sample_point','sb_table1.csv','p.1167 Tab.1, terminal structure. Not an endpoint.',url))
    elif phase=='X':
        groups.append((1070,phase,f1,'single_crystal_reference','X01_o.json','Nb28Ni33.5(2)Sb12.5(2), single crystal. Assigned at 1070 K via 2005 Table 1, p.1167.', 'https://doi.org/10.1006/jssc.2001.9273'))
    else:
        groups.append((1070,phase,(f1+' '+f2).strip(),'ocr_'+k,'sb_table1.csv','p.1167 Tab.1. '+warning,url))
make(s,groups+samples)
# Optional substitutions. Each replacement substitutes a whole prior group. Never add all options together.
# Includes points at a slightly different temperature for a separate check.
extra=[
 (1070,'mu_legacy','Nb6Ni7','old_model_label','NbSb_05_c.json','p.1166 prose only. Label like Tokunaga et al. 2007, not a measured point.',pub),
 (1074,'mu_1074_expt','Nb58.2Ni41.8 Nb51.8Ni48.2','binary_literature','NbNi-UQ.pdf','Sun et al., pp.23-24, citing Svechnikov et al. [44]','https://par.nsf.gov/servlets/purl/10464112#page=23'),
 (1070,'mu_Nb_rich','Nb56.2Ni43.8','binary_one_limit','NbNi-UQ.pdf','Sun et al. p.23, lower Ni concentration against BCC only, citing [26]','https://par.nsf.gov/servlets/purl/10464112#page=23'),
 (1223.15,'Nb3Sb_950','Nb74Sb26 Nb75.3Sb24.7','binary_experimental_other_T','NbSb26PMC.pdf','Broz et al. p.3 Sect.4.1 EPMA-WDX 950 C only','https://doi.org/10.1039/d6ra04785h')]
make(s,extra,'Nb-Ni-Sb_options.csv')
for r in read('Nb-Ni-Sb.csv'):
    assert float(r['xSb'])<.67
    assert r['phase'] not in ('Sb','NiSb2','NbSb')
print('1070 K excludes Sb-rich samples at 870 K.')
