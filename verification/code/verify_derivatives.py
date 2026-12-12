# Independent check of every gradient entry used in the mean-value forms of verify13_exact.py.
# Reference: W_direct built from hand-coded F, F' (sections 1,3); partial derivatives by high-precision
# numerical differentiation (mpmath.diff), NOT by sympy.  Compares with the arb-evaluated sympy entries.
import random
from mpmath import mp, mpf, diff
from flint import arb, ctx
import verify13_exact as X
mp.dps = 60; ctx.prec = 300
def Wd(p, s):
    B = 2**(p-1)-1
    F  = ((1+s)**p+(1-s)**p)/2-1-B*s**p
    Fp = p*((1+s)**(p-1)-(1-s)**(p-1))/2-p*B*s**(p-1)
    return (s*(1-s)*Fp-(2-3*s)*F)/(s**3*(1-s)**2)
# (function, gradient orders) : W=(0,0), dW=(0,1), V=(1,0), dV=(1,1)
order = {'W': (0, 0), 'dW': (0, 1), 'V': (1, 0), 'dV': (1, 1)}
random.seed(1); worst = 0
for name in ['W', 'dW', 'V', 'dV']:
    i, j = order[name]; e, ep, es = X.G[name]
    for _ in range(25):
        pv = mpf(random.uniform(2.01, 2.54)); sv = mpf(random.uniform(0.06, 0.97))
        P, S = arb(str(pv)), arb(str(sv))
        for lam, (di, dj) in [(e, (0, 0)), (ep, (1, 0)), (es, (0, 1))]:
            ref = diff(Wd, (pv, sv), (i+di, j+dj))
            val = lam(P, S)
            m = mpf(val.mid().str(55, radius=False))
            rel = abs(m-ref)/max(abs(ref), mpf('1e-30'))
            worst = max(worst, rel)
    print(f"{name:3s}: value, d/dp, d/ds checked at 25 random points")
print("worst relative discrepancy:", mp.nstr(worst, 3))
