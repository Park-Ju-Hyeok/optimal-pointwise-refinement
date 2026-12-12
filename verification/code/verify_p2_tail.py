# p in (2,2+eb], t=1-s in (0,t0].  Phi=Q-g.  Q(2,t)=(1+t)/2 exactly.
# Phi >= -C*eps + (1-t^eps)/2 - eps/2  with C>=sup|dQ/dp|; need (1-t0^eps)/eps > 2C+1 for eps<=eb.
import sympy as sp
from flint import arb, ctx
ctx.prec=160
K=16
p=sp.symbols('p')
B=2**(p-1)-1
def binom(k):
    e=sp.Integer(1)
    for j in range(k): e*= (p-j)
    return e/sp.factorial(k)
a=[sp.Integer(0)]+[binom(k)*(-1)**k*(2**(p-1-k)-B) for k in range(1,K+3)]
n={k:(1-k)*a[k]+(k-4)*a[k-1] for k in range(2,K+2)}
# sanity at p=2:  n2=n3=1/2, others 0
print("n_k(2):",[sp.nsimplify(n[k].subs(p,2)) for k in range(2,8)])
mod=[{'log':lambda x:arb(x).log(),'exp':lambda x:arb(x).exp()}]
dn={k:sp.lambdify(p,sp.diff(n[k],p),modules=mod) for k in range(2,K+1)}
def I(a_,b_): return arb((a_+b_)/2,(b_-a_)/2)
def Cbound(eb,t0):
    P=I(2.0,2+eb); T=I(0.0,t0)
    tot=arb(0)
    for k in range(2,K+1):
        v=dn[k](P)
        tot+= abs(v)*T**(k-2) if False else v.abs_upper()*arb(t0)**(k-2)
    tail=sum(62*k*k*arb(t0)**(k-2) for k in range(K+1,K+80))   # |dn_k/dp|<=62k^2 (k>K)
    return (tot+tail).upper()
if __name__=="__main__":
    import sys
    eb,t0=float(sys.argv[1]),float(sys.argv[2])
    C=Cbound(eb,t0)
    L0=-arb(t0).log()
    lhs=(1-arb(t0)**arb(eb))/arb(eb)     # min over eps<=eb at eps=eb, t=t0
    print("C <=",C," need (1-t0^eb)/eb=",lhs," > 2C+1=",2*C+1, " OK" if lhs>2*C+1 else " FAIL")
