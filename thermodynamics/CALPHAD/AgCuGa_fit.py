# Independent check of the reported enthalpy fit; separate from CALPHAD Gibbs energies
# D. Jendrzejczyk-Handzlik et al., Calphad 44, 39-47 (2014), DOI 10.1016/j.calphad.2013.07.009, Eq. 6, Tables 3 and 5.
def hm(ag,cu,ga,T):
    q=ag+cu+ga
    a,b,c=ag/q,cu/q,ga/q
    def rk(x,y,*L):
        return x*y*sum(A*(x-y)**k for k,A in enumerate(L))
    return (rk(a,b,15123.22,-426.26)
            +rk(a,c,-24976.86+14.99*T,-41254.32+18.24*T,-24970.38+14.11*T)
            +rk(b,c,-48946.72+11.36*T,-92977.02+42.98*T,-99661.86+66.66*T)
            +a*b*c*(a*(-12267.57-65.68*T)+b*(-456770.20+329.24*T)+c*(77235.56-110.39*T)))/1000.
if __name__=='__main__':
    for x,y,h in [(.1061,.4469,-7.936),(.255,.3725,-6.848),(.453,.2735,-5.385)]:
        print(x,hm(x,y,y,1128),h)
