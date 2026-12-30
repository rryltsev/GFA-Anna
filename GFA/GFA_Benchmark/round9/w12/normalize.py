"""Conservative formula reader. No stoichiometry guessed for absent multipliers or unnamed components."""
import re,collections,math,unicodedata
periodic=set("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og""".split())
def unpack(raw):
    t=re.sub(r'\s+','',unicodedata.normalize('NFKC',raw))
    if not t:raise ValueError('blank')
    t=re.sub(r'(?<=\d)\[\d+\]$','',t)
    t=re.sub(r'(?<=\d)[–—-](?=[A-Z(\[{])','',t)
    closer={'(':')','[':']','{':'}'}
    number=re.compile(r'(?:\d+(?:\.\d+)?|\.\d+)')
    atom=re.compile('[A-Z][a-z]?')
    def run(i,end,depth=0):
        if depth>8:raise ValueError('depth')
        v=collections.defaultdict(float)
        while i<len(t) and t[i]!=end:
            if t[i]in closer:
                part,i=run(i+1,closer[t[i]],depth+1)
                a=sum(part.values())
                if a<=0:raise ValueError('empty group')
                part={k:m/a for k,m in part.items()}
            else:
                z=atom.match(t,i)
                if not z or z[0]not in periodic:raise ValueError('syntax')
                i=z.end();part={z[0]:1.}
            m=number.match(t,i)
            if not m:raise ValueError('missing ratio')
            i=m.end();y=float(m[0])
            for k,x in part.items():v[k]+=x*y
        if end and i>=len(t):raise ValueError('brackets')
        return v,i+1
    comp,_=run(0,None)
    a=sum(comp.values())
    if not (abs(a-100)<=0.2+1e-10 or abs(a-1)<=0.002+1e-10):raise ValueError('sum')
    return {k:x/a for k,x in sorted(comp.items())if x>0}
def test():
    for s in ['[Cu50Zr50]92Al8[24]','(Cu1Zr1)92Al8','Cu46–Zr46–Al8','Cu0.46Zr0.46Al0.08','{(Cu1Zr1)1}92Al8Ta0']:
        assert unpack(s)==dict(Al=.08,Cu=.46,Zr=.46)
    for s in ['(CuNi)25La60Al15','Pd81.5Cu2Si6.5','(Cu50Zr50]92Al8','Cu50Zr50Al-5','Al50Cu25X25','Cu50Zn50 wt%','La66(Cu,Ni)20Al14']:
        try:unpack(s)
        except ValueError:continue
        raise AssertionError(s)
    assert abs(unpack('(Ni8Nb5)99.8Sb0.2')['Nb']-5/13*.998)<1e-10
if __name__=='__main__':test()
