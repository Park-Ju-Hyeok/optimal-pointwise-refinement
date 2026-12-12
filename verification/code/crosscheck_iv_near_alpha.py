# independent mpmath.iv re-implementation of verify_near_alpha.py (conditions (a),(b)) and of (c) on selected p-boxes
import sys, time
from mpmath import iv, mpf
iv.dps=50
K=16
def I(a,b): return iv.mpf([a,b])
def coeffs(P):
    B=iv.mpf(2)**(P-1)-1
    a=[iv.mpf(0)]; c=iv.mpf(1)
    for k in range(1,K+3):
        c=c*(P-(k-1))/k
        a.append(c*(-1)**k*(iv.mpf(2)**(P-1-k)-B))
    return [None,None]+[(1-k)*a[k]+(k-4)*a[k-1] for k in range(2,K+2)]
def qbounds(P,t0):
    n=coeffs(P); T=I(0,t0); s=iv.mpf(0)
    for k in range(3,K+1): s+=(k-2)*n[k]*T**(k-3)
    tail=sum(6*k*k*iv.mpf(t0)**(k-3) for k in range(K+1,K+60))
    s=s+iv.mpf([-tail.b,tail.b])
    return s.a,s.b
def check_box(pa,pb,t0):
    P=I(pa,pb); q0=coeffs(P)[2]; q0hi=q0.b
    ql,qu=qbounds(P,t0)
    if not ql>0: return False,False
    qmin,qmax=iv.mpf(ql),iv.mpf(qu)
    kappa=(P-2)/(qmax-(P-2)*qmin)
    lhs=iv.mpf(q0hi)**(3-P); rhs=(P-1)/2*kappa**(P-2)/(1+qmax*kappa)
    okT=(lhs-rhs).b<0
    okt0=(iv.mpf(q0hi)+qmax*iv.mpf(t0)-(P-1)/2*iv.mpf(t0)**(P-2)).b<0
    return okT,okt0
def cover(pa,pb,t0,k=0,out=None):
    r=check_box(pa,pb,t0)
    if r[0] and r[1]: out.append((pa,pb)); return
    assert k<30,(pa,pb,r)
    m=(pa+pb)/2; cover(pa,m,t0,k+1,out); cover(m,pb,t0,k+1,out)
if __name__=="__main__":
    out=[]; cover(2.4,2.5453867569166,0.05,0,out); print("(a),(b) iv: [2.4,alpha_hi]  p-boxes:",len(out))
    out=[]; cover(2.3,2.4,0.05,0,out); print("(a),(b) iv: [2.3,2.4]       p-boxes:",len(out))
