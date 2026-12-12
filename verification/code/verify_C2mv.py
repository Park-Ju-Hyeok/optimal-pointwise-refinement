"""mean-value form for C2' main region."""
import sys, math, time
import sympy as sp
from mpmath import mp, mpf, iv, diff, log
from verify_C2 import dn, up, g as g_plain, RHO
iv.dps=40
q,s=sp.symbols('q s')
B=2**(q-1)-1; E=2**(q-1)*sp.log(2)
dF=((1+s)**q*sp.log(1+s)+(1-s)**q*sp.log(1-s))/2-E*s**q-B*s**q*sp.log(s)
Dp=2**(q-2)-1+q*2**(q-2)*sp.log(2)
import os
rho=sp.Rational(int(os.environ.get("RNUM","974677")),1000000)
G=dF-rho*Dp*s**2*(1-s)
mods=[{'log':iv.log,'exp':iv.exp,'mpf':iv.mpf},'mpmath']
fG=sp.lambdify((q,s),G,modules=mods)
fGq=sp.lambdify((q,s),sp.diff(G,q),modules=mods)
fGs=sp.lambdify((q,s),sp.diff(G,s),modules=mods)
def gmv(Q,S):
    mq=iv.mpf(Q.mid); ms=iv.mpf(S.mid)
    v=fG(mq,ms)
    return v+fGq(Q,S)*(Q-mq)+fGs(Q,S)*(S-ms)
def split(a,b,c,d):
    if (d-c)*1.0 > (b-a)*0.5: m=(c+d)/2; return [(a,b,c,m),(a,b,m,d)]
    m=(a+b)/2; return [(a,m,c,d),(m,b,c,d)]
def main(q0,q1,s0,s1,maxbox=3_000_000):
    st=[(q0,q1,s0,s1)]; n=0
    while st:
        a,b,c,d=st.pop(); n+=1
        if n>maxbox: return n,'LIMIT'
        Q=iv.mpf([a,b]); S=iv.mpf([c,d])
        if g_plain(Q,S).a>0 or gmv(Q,S).a>0: continue
        if d-c<1e-13 and b-a<1e-13: return n,('FAIL',(a,b,c,d))
        st+=split(a,b,c,d)
    return n,'OK'
def cross():
    mp.dps=50
    for q_,s_ in [(mpf('2.1'),mpf('0.91')),(mpf('2.4'),mpf('0.5'))]:
        Gf=lambda x,y: ((1+y)**x*log(1+y)+(1-y)**x*log(1-y))/2-2**(x-1)*log(2)*y**x-(2**(x-1)-1)*y**x*log(y)-mpf(int(os.environ.get("RNUM","974677")))/1000000*(2**(x-2)-1+x*2**(x-2)*log(2))*y**2*(1-y)
        for nm,f,d in [("G",fG,None),("Gq",fGq,(1,0)),("Gs",fGs,(0,1))]:
            num=Gf(q_,s_) if d is None else diff(Gf,(q_,s_),d)
            ex=f(iv.mpf(q_),iv.mpf(s_)).mid
            print(nm,"rel err",mp.nstr(abs(num-ex)/abs(num),4))
if __name__=="__main__":
    if sys.argv[1]=="cross": cross()
    else:
        a=[float(x) for x in sys.argv[1:5]]; mb=int(sys.argv[5]) if len(sys.argv)>5 else 3000000
        t0=time.time(); print(a,main(a[0],a[1],a[2],a[3],mb),f"{time.time()-t0:.1f}s",flush=True)
