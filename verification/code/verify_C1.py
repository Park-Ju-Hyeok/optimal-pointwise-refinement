"""C1: K0(s)=V0(s)/(s^2(1-s)), V0=d_pF at p=2. Locate unique min on [0.1,1)."""
import sys, math, time
import sympy as sp
from mpmath import mp, mpf, iv, diff, log, findroot
iv.dps=50
dn=lambda x: math.nextafter(x,-math.inf); up=lambda x: math.nextafter(x,math.inf)
s=sp.symbols('s')
V0=((1+s)**2*sp.log(1+s)+(1-s)**2*sp.log(1-s))/2-2*sp.log(2)*s**2-s**2*sp.log(s)
K0=V0/(s**2*(1-s))
N0=s*(1-s)*sp.diff(V0,s)-(2-3*s)*V0
mods=[{'log':iv.log,'exp':iv.exp,'mpf':iv.mpf},'mpmath']
fK=sp.lambdify(s,K0,modules=mods); fN=sp.lambdify(s,N0,modules=mods)
fN1=sp.lambdify(s,sp.diff(N0,s),modules=mods)
def signcheck(f,a,b,pos,maxbox=2_000_000):
    st=[(a,b)]; n=0
    while st:
        x,y=st.pop(); n+=1
        assert n<maxbox,"LIMIT"
        v=f(iv.mpf([x,y]))
        if (v.a>0) if pos else (v.b<0): continue
        assert y-x>1e-15,("FAIL",x,y)
        m=(x+y)/2; st+=[(x,m),(m,y)]
    return n
if __name__=="__main__":
    mp.dps=40
    # cross-check symbolic derivative vs numeric
    Nf=lambda x: x*(1-x)*diff(lambda y:((1+y)**2*log(1+y)+(1-y)**2*log(1-y))/2-2*log(2)*y**2-y**2*log(y),x)-(2-3*x)*(((1+x)**2*log(1+x)+(1-x)**2*log(1-x))/2-2*log(2)*x**2-x**2*log(x))
    x0=mpf('0.7'); print("N0 crosscheck", mp.nstr(abs(Nf(x0)-fN(iv.mpf(x0)).mid),5))
    a=0.9135193; b=0.9135195
    print("N0<0 on [0.1-,a]:",signcheck(fN,dn(0.1),a,False))
    print("N0>0 on [b,0.999+]:",signcheck(fN,b,up(0.999),True))
    print("N0'>0 on [a,b]:",signcheck(fN1,a,b,True))
    Kb=fK(iv.mpf([a,b])); print("K0 on [a,b] in:",Kb)
    # K0(0.1) and endpoint
    print("K0(0.1)=",fK(iv.mpf(0.1)))
    c_hi=fK(iv.mpf('0.91351936011657838666')).b
    print("c2 upper bound (value at near-min point):",c_hi)
