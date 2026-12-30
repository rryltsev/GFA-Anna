"""Secondary checks of binary edges and X. No downloading, no prediction or target data."""
from support import *
from collections import defaultdict
from PIL import Image

log={r['path']:r for r in [json.loads(t) for t in (d/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()] if r.get('sha256')}

def url(n,p=None):
    assert digest(n)==log[n]['sha256']
    return log[n]['url']+(f'#page={p}' if p else '')
def run(a,y,target,threshold,margin):
    row=a[y]
    starts_ends=np.flatnonzero(np.diff((row<threshold).astype(int),prepend=0,append=0)).reshape(-1,2)
    centers=[(l+r-1)/2 for l,r in starts_ends if abs((l+r-1)/2-target)<margin]
    assert len(centers)==1,(y,target,centers)
    return float(centers[0])

# Occupancy check, using the 8 Pnnm operations in this one CIF, no eval of external content.
cif='1526921.cif'
t=(d/cif).read_text(encoding='utf8')
assert re.search(r'_cell_formula_units_Z\s+1\b',t)
assert t.split('_symmetry_equiv_pos_as_xyz')[1].split('loop_')[0].strip().splitlines()==[
    'x,y,z','-x,-y,z','x+1/2,-y+1/2,-z+1/2','-x+1/2,y+1/2,-z+1/2',
    '-x,-y,-z','x,y,-z','-x-1/2,y-1/2,z-1/2','x-1/2,-y-1/2,z-1/2']
positions=defaultdict(float)
content=defaultdict(float)
sites=[]
for line in t.split('_atom_site_U_iso_or_equiv')[1].strip().splitlines():
    label,element,xx,yy,zz,w,_=line.split()
    x,y,z,occ=map(float,(xx,yy,zz,w))
    ops=[(x,y,z),(-x,-y,z),(x+.5,-y+.5,-z+.5),(-x+.5,y+.5,-z+.5),
        (-x,-y,-z),(x,y,-z),(-x-.5,y-.5,z-.5),(x-.5,-y-.5,z-.5)]
    atoms={tuple(np.round(np.array(c)*1e6).astype(int)%1000000) for c in ops}
    for a in atoms:positions[a]+=occ
    content[element]+=occ*len(atoms)
    sites.append((label,element,x,y,z,occ,len(atoms),round(occ*len(atoms),8),cif,url(cif),digest(cif)))
assert len(positions)==74 and all(abs(v-1)<1e-10 for v in positions.values())
assert np.allclose([content[e] for e in ('Nb','Ni','Sb')],[28,33.56,12.44])
form='Nb28Ni33.56Sb12.44'
assert form in t.replace(' ','')
save('X_sites.csv','site element x y z occupancy multiplicity count source URL sha256',sites)
make('Nb-Ni-Sb',[(1070,'X','Nb28Ni33.56Sb12.44','same_structure_COD','1526921.cif',
    'Structural sensitivity only, no equilibration T given in CIF. 1070 K via Lomnytska Table 1.',url(cif))],'X_option.csv')
assert max(abs(fractions(form,'Nb-Ni-Sb')-fractions('Nb28Ni33.5Sb12.5','Nb-Ni-Sb')))<.001
print('CIF',dict(content),len(positions),'fully occupied atom positions')

# Muramatsu et al., 1975. Table 2 p.66, Ni mass fractions. A dash remains a missing value.
mur='Muramatsu75.pdf'
ni,nb=58.6934,92.90637
table={
 750:[.910,.665,.638,None,None,.010],
 800:[.896,.665,.638,None,None,.010],
 820:[.890,.665,.638,None,None,.010],
 840:[.884,.665,.638,None,None,.010],
 900:[.865,.665,.638,.393,.330,.015],
 970:[.838,.665,.638,.399,.330,.015],
 1000:[.830,.665,.638,.402,.329,.015],
 1030:[.818,.665,.638,.405,.327,.025]}
def xni(w):
    return w/ni/(w/ni+(1-w)/nb)
def form_ni_nb(w):
    return f'Ni{100*xni(w):.8f}Nb{100*(1-xni(w)):.8f}'
fields=[('alpha_beta','(Ni)'),('beta_alpha','NbNi3'),('beta_gamma','NbNi3'),
        ('gamma_beta','mu'),('gamma_delta','mu'),('delta_gamma','(Nb)')]
res=[]
for tc,vals in table.items():
    for (col,phase),w in zip(fields,vals):
        if w is None:
            q=('', '', '', 'dash in original')
        else:
            u=xni(w)
            assert abs(u*ni/(u*ni+(1-u)*nb)-w)<1e-11
            q=(format(w,'.3f'),round(1-u,10),round(u,10),'interface, diffusion couple')
        res.append([tc,round(tc+273.15,2),col,phase,*q,mur,url(mur,6),digest(mur)])
save('Mur_table2.csv','T_C T_K column phase wNi xNb xNi status source URL sha256',res)
assert round(100*xni(.665),1)==75.9 and round(100*xni(.638),1)==73.6
assert round(100*(1-xni(.330)),1)==56.2
assert all(table[k][3:5]==[None,None] for k in (750,800,820,840))
print('800 C', [None if w is None else round(100*xni(w),5) for w in table[800]])
print('900 C mu', [round(100*xni(w),5) for w in table[900][3:5]])
save('retired.csv','filename phase T_K index reason source URL sha256',
    [['Nb-Ni-Sb_options.csv','mu_Nb_rich',1070,0,
      'Sun p.23 cites 1070 K but Table 2 of [26] starts at 900 C (1173.15 K) for mu. Exclude from 1070 K.',mur,url(mur,6),digest(mur)]])
opts=[]
for phase,cols in [('NbNi3',[2,1]),('fcc_limit',[0]),('bcc_limit',[5])]:
    opts.append((1073.15,phase,[form_ni_nb(table[800][i]) for i in cols],
        'binary_diffusion_other_T',mur,'p.66 Table 2, row 800 C. Mass converted to atomic fractions.',url(mur,6)))
opts.append((1173.15,'mu',[form_ni_nb(table[900][i]) for i in (4,3)],
    'binary_diffusion_other_T',mur,'p.66 Table 2, row 900 C. No row for mu at 800 C.',url(mur,6)))
# 950 C solvus and approximate 800 C value in an older report, kept distinct.
p='NbSb26PMC.pdf'
opts.extend([
 (1223.15,'bcc_limit_Sb','Nb97.7Sb2.3','binary_annealed_other_T',p,
  'Sec.4.1, p.3, 950 C maximum in (Nb). As-cast value disregarded.',url(p,3)),
 (1073.15,'bcc_limit_Sb','Nb96Sb4','secondary_approx_other_T',p,
  'Sec.4.1, p.3, approximate 800 C solubility citing Myzenkova et al. [10], no primary table.',url(p,3))])
# Ni-Sb CALPHAD graph. x axes at 20-40 at.% and y axes at 1500 and 700 K.
nf='NiSb08_4.jpg'
a=np.array(Image.open(d/nf).convert('L'))
assert a.shape==(363,381)
y=round(7+(1500-1070)/800*(324-7))
xs=[run(a,y,149,145,2),run(a,y,204,145,2)]
assert xs==[149,203.5]
sb=[round(20+20*(x-54)/(372-54),1) for x in xs]
print('Ni-Sb projected',y,xs,sb)
opts.append((1070,'beta_Ni3Sb',[f'Ni{100-v:.1f}Sb{v:.1f}' for v in sb],
    'model_instead_of_Ni5Sb2',nf,'Fig.4, CALPHAD curves at y=177. +/-0.13 at.% raster only.',url(nf)))
make('Nb-Ni-Sb',opts,'binary_options.csv')
# Fig.1 in Joubert 2004 is a compilation. Do not impute 1070 K.
n='TaMu04_1L.jpg'
a=np.array(Image.open(d/n).convert('L'))
xx=[run(a,861,j,130,3) for j in (130,388,646,904,1162)]
c=np.polyfit(xx,[40,45,50,55,60],1)
res=[]
for el,y,xx in [('Ta',112,[740,902]),('Nb',251,[628,1000])]:
    for j,q in enumerate(xx):
        x=run(a,y,q,130,4)
        xA=np.polyval(c,x)
        res.append([el+'-Ni','mu',j,y,x,round(xA,2),round(100-xA,2),'unspecified','literature envelope only',n,url(n),digest(n)])
print('Fig.1 envelopes',[(r[0],r[5],r[6]) for r in res])
save('mu_envelopes.csv','edge phase index y_px x_px A_atpct Ni_atpct T_K status source URL sha256',res)

# Ag-Ni Table II, author-posted text only. Values not used as ternary inputs.
ag='Ag17_c.json'
agurl='https://www.researchgate.net/publication/312545197_Thermodynamic_Modeling_of_Ag-Ni_System_Combining_Experiments_and_Molecular_Dynamic_Simulation'
assert data(ag)['message']['DOI']=='10.1007/s11664-016-5246-2'
rows=[]
for k,sec,phase,x,u in [(1023,1900800,'(Ag)',1.21,.89),(1023,1900800,'(Ni)',98.79,.67),
                       (1473,259200,'L1',2.29,0),(1473,259200,'(Ni)',99.76,2.48)]:
    rows.append(['Ag-Nb-Ni',k,sec,phase,round(1-x/100,7),0,round(x/100,7),u,'binary_only_EPMA_index',
        'p.2284 Tab.II and Fig.4, no original raster. Zero spread for L1 as printed.',agurl,ag,digest(ag)])
save('AgNi_only.csv','system T_K seconds phase xAg xNb xNi reported_spread_Ni_atpct kind locator URL metadata metadata_sha256',rows)

# Independent Ni-P edge, not a triangle. 1070 K = 796.85 C is below LT/HT changes.
f='NiP09_2.jpg'
a=np.asarray(Image.open(d/f).convert('L'))
xx=[run(a,334,x,128,2) for x in (79,151,224,296,368)]
pp=np.polyfit(xx,[20,25,30,35,40],1)
y=round(276-(1070-273.15-800)*110/200)
assert y==278 and a.shape==(367,375)
k=np.where(a[y,262:289]<128)[0]+262
assert np.all(k==np.arange(268,281))
bp=np.polyval(pp,[min(k),max(k)])
pts=[]
for j,v in enumerate(bp):
    x=round(v,1)
    pts.append(['Ni-P-Ta',1070,'Ni2P',j,[268,280][j],y,round(1-x/100,4),x/100,0,
        'binary_only_approx',f,'Fig.2, Ni2P black band edges. Do not infer ternary area.',url(f),digest(f)])
print('Ni2P P_atpct',bp)
save('NiP_only.csv','system T_K phase index x_px y_px xNi xP xTa status source locator URL sha256',pts)
