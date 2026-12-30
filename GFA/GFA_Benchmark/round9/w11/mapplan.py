"""Visual transcription from 950px-high previews (u right, v down), chemical order Co-Nb-Ni."""
from round9.w11.extra import *
# Open symbols only, separately from black numbered overall alloy points.
M={
1375:('cn18g6',107,948.5,831.5,101,{
'bNb':[(505,144),(519,157),(543,162),(559,160)],
'mu':[(337,432),(460,431),(632,428),(708,418),(740,470),(666,473),(645,474),(602,472),(581,473),(567,475),(500,485),(412,488),(305,489)],
'lambda':[(265,558),(381,574),(489,598),(579,621),(588,632),(591,642),(531,660),(349,651)],
'lambda_prime':[(209,655),(287,670)],
'alpha':[(659,624),(669,618),(721,615),(740,613),(754,610),(816,601),(849,652),(751,666),(660,645),(658,635)],
'gamma':[(130,791),(235,791),(484,783),(647,779),(753,767),(905,754)]}),
1200:('cn18y12',107,952,834,102,{
'bNb':[(511,134),(523,133),(533,133),(541,135),(555,142)],
'mu':[(339,434),(412,436),(528,434),(658,434),(718,428),(754,489),(695,489),(638,487),(577,487),(531,486),(474,489),(414,489),(306,490)],
'lambda':[(250,588),(374,595),(464,602),(540,614),(619,634),(616,651),(558,660),(485,661),(420,657)],
'alpha_prime':[(208,660),(236,673),(274,686),(320,690)],
'alpha':[(724,645),(751,631),(796,631),(832,630),(861,670),(816,671),(744,667),(733,660)],
'gamma':[(117,820),(157,821),(216,819),(269,818),(376,822),(541,817),(664,820),(720,816),(818,814),(935,808)]})}
pr='B-Fe-Pr'
P0='FeB Fe2B PrB6 PrB4 Pr2B5 Pr2Fe17 Pr2Fe14B Pr1.1Fe4B4 Pr5Fe2B6'.split()
def mapplan():
    extra()
    p=D/'mapplan.json';h=D/'mapplan.sha256'
    if '--figures'in sys.argv:
        assert not p.exists()and not h.exists()
        files=[D/'mapplan.py',D/'extra.sha256',d/'cn18g6.png',d/'cn18y12.png',d/'pr20.json',d/'pr20y11.jpg',d/'pr20y11.png',w/'w09/Резерв_09.csv']
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),tasks=[
            'Co-Nb-Ni: visual and automated detection of open phase symbols, no outcome measurements taken from charts. Compare extremes with gamma boundaries of figure 13. Constrain edge points to the known edge. Contrast H15 with observed coordinates vs convex field approximation including continuous edges and a discrete reconstruction from a local distance transform. Compare 1200,1375 K separately. Prior ORCHID values and five compositions known.',
            'B-Fe-Pr: test nominal compounds in Chen Fig.11, with and without each compound and Pr1+x sensitivity x=0, 0.05, 0.10, 0.15. Only Fe72Pr6B22 with upper limit, no statistics. Verify optical alignment, keep uncertain origin of the lines apart from the samples.'],
            sha256={a.as_posix():sha(a)for a in sorted(set(files))}))
        h.write_text(sha(p),encoding='ascii')
    assert h.read_text()==sha(p)
    for p,h in js(p)['sha256'].items():assert sha(p)==h,p
if __name__=='__main__':mapplan()
