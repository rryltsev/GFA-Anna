"""Diagnostic only. Do not promote raster sample markers to equilibrium endpoints."""
from support import *
s='Ni-P-Ta'
# Positions of labels projected onto the binary edges (manual centre estimates, 2167 x 1176).
edge=[('Ta',52,1073),('Ni',1738,1076),('TaP',471,357),('NiP2',1177,117),
      ('Ta5P3',369,539),('Ta2P',344,589),('Ta3P',263,717),('Ni3P',1526,717),
      ('Ni2P',1455,590),('Ni5P4',1360,433),('Ni5P2',1499,667),('Ni12P5',1485,648)]
# The 2nd specimen is compared with two different chemical assignments.
markers=[('1','Ta4NiP',459,837),('2','TaNi2P',1143,713),('2a','Ta0.95Ni2.05P',1143,713),
         ('3L','Ta5Ni4P4',828,633),('3R','Ta4.81Ni4.19P4',857,633),
         ('4L','Ta1.10Ni0.90P',887,588),('4R','Ta0.82Ni1.18P',984,589),
         ('5','TaNiP2',898,358),('6','Ta0.92Ni0.08P2',674,118)]
M=np.array([fractions(n,s) for n,x,y in edge])
P=np.array([[x,y] for n,x,y in edge])
affine=np.linalg.lstsq(M,P,rcond=None)[0]
res=[]
for lab,n,x,y in [('anchor',*e) for e in edge]+markers:
    xx,yy=fractions(n,s)@affine
    res.append([lab,n,x,y,round(xx,1),round(yy,1),round(np.hypot(xx-x,yy-y),1),
                'registration check only','TaP_large1.jpg',digest('TaP_large1.jpg')])
save('ta_registration.csv','specimen formula x_px y_px formula_x_px formula_y_px offset_px status source sha256',res)
print('vertices [Ni,P,Ta] extrapolated with no constraint on apex',np.round(affine,2))
print('anchor RMS px',np.sqrt(np.mean(np.sum((M@affine-P)**2,axis=1))))
print('marker offset vs formula, px:',[(r[0],r[6]) for r in res[len(edge):]])
