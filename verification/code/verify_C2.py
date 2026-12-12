"""C2': d_q K_q(s) >= rho0 * D'(q) on q in [2, 2.54539+], s in [0.1-, 1) (interval arithmetic, mpmath iv)
 main:  s in [0.1-, 0.999+]   g(q,s)=d_qF - rho0 D'(q) s^2 (1-s) > 0
 tail:  t=1-s in (0, t0=0.002]
"""
import sys, math, time
import sympy as sp
from mpmath import mp, mpf, iv, diff, log
dn=lambda x: math.nextafter(x,-math.inf); up=lambda x: math.nextafter(x,math.inf)
iv.dps=40
import os
RNUM=int(os.environ.get("RNUM","974677"))
RHO=iv.mpf(RNUM)/1000000
def Dp(q):  # D'(q), D=q(2^(q-2)-1)
    return 2**(q-2)-1+q*2**(q-2)*iv.log(iv.mpf(2))
def g(q,s):
    one=iv.mpf(1); a=one+s; b=one-s
    B=iv.mpf(2)**(q-1)-1; E=iv.mpf(2)**(q-1)*iv.log(iv.mpf(2))
    dF=(a**q*iv.log(a)+b**q*iv.log(b))/2-E*s**q-B*s**q*iv.log(s)
    return dF-RHO*Dp(q)*s**2*(1-s)
def split(a,b,c,d):
    if (d-c)/max(c,1e-3)*1.0 > (b-a)/2*1.0: m=(c+d)/2; return [(a,b,c,m),(a,b,m,d)]
    m=(a+b)/2; return [(a,m,c,d),(m,b,c,d)]
def main(q0,q1,s0,s1,maxbox=5_000_000):
    st=[(q0,q1,s0,s1)]; n=0
    while st:
        a,b,c,d=st.pop(); n+=1
        if n>maxbox: return n,'LIMIT'
        if g(iv.mpf([a,b]),iv.mpf([c,d])).a>0: continue
        if d-c<1e-14 and b-a<1e-14: return n,('FAIL',(a,b,c,d))
        st+=split(a,b,c,d)
    return n,'OK'
# tail: A(q,t)=(2-t)^q/2-1-B(1-q..)
_q,_t=sp.symbols('q t')
_B=2**(_q-1)-1
_A=(2-_t)**_q/2-1-_B*(1-_t)**_q
_dtq=sp.diff(_A,_t,_q)          # d_t d_q A
_f=sp.lambdify((_q,_t),_dtq,modules=[{'log':iv.log,'exp':iv.exp,'mpf':iv.mpf},'mpmath'])
def tail(q0,q1,t0=0.002,maxdepth=40):
    def ok(a,b,k=0):
        Q=iv.mpf([a,b]); T=iv.mpf([0,t0])
        L=_f(Q,T).a - iv.mpf(t0)*iv.log(1/iv.mpf(t0))/2
        need=(RHO*Dp(Q)).b
        if L>need: return 1
        assert k<maxdepth,('TAIL FAIL',a,b,L,need)
        m=(a+b)/2; return ok(a,m,k+1)+ok(m,b,k+1)
    return ok(q0,q1)
def crosscheck():
    mp.dps=60
    qq,tt=mpf('2.3'),mpf('0.37')
    A=lambda q,t:(2-t)**q/2-1-(2**(q-1)-1)*(1-t)**q
    num=diff(A,(qq,tt),(1,1))
    ex=_f(iv.mpf(qq),iv.mpf(tt)).mid
    print("d_t d_q A crosscheck rel err:",mp.nstr(abs(num-ex)/abs(num),5))
    # d_qF vs numeric d_q of F
    F=lambda q,s:((1+s)**q+(1-s)**q)/2-1-(2**(q-1)-1)*s**q
    for q_,s_ in [(mpf('2.2'),mpf('0.9')),(mpf('2.5'),mpf('0.3'))]:
        num=diff(lambda x:F(x,s_),q_)
        iv.dps=40
        a_=1+s_;b_=1-s_;B=2**(q_-1)-1;E=2**(q_-1)*log(2)
        ex=(a_**q_*log(a_)+b_**q_*log(b_))/2-E*s_**q_-B*s_**q_*log(s_)
        print("d_qF rel err:",mp.nstr(abs(num-ex)/abs(num),5))
if __name__=="__main__":
    w=sys.argv[1]
    QH=up(2.54539)
    if w=="cross": crosscheck()
    if w=="tail":
        t0=time.time(); print("tail boxes:",tail(2.0,QH),f"{time.time()-t0:.1f}s")
    if w=="main":
        t0=time.time(); print(main(2.0,QH,dn(0.1),up(0.999)),f"{time.time()-t0:.1f}s")
