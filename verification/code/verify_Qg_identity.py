# s^3 W = Q(t) - g(t)   (13.5),  t = 1-s,  Q = sum_{k>=2} n_k t^{k-2},  g = (t^{p-2}/2)((p-1)+(3-p)t)
# checked at 300 random (p,t) against the definition W = N/(s^3(1-s)^2), 60 digits.
import random
from mpmath import mp, mpf, binomial
mp.dps = 60
def Wdef(p, s):
    B = 2**(p-1)-1
    F  = ((1+s)**p+(1-s)**p)/2-1-B*s**p
    Fp = p*((1+s)**(p-1)-(1-s)**(p-1))/2-p*B*s**(p-1)
    return (s*(1-s)*Fp-(2-3*s)*F)/(s**3*(1-s)**2)
def Qg(p, t, Kt=120):
    B = 2**(p-1)-1
    a = [mpf(0)]+[binomial(p, k)*(-1)**k*(2**(p-1-k)-B) for k in range(1, Kt+2)]
    Q = sum(((1-k)*a[k]+(k-4)*a[k-1])*t**(k-2) for k in range(2, Kt+1))
    return Q - t**(p-2)/2*((p-1)+(3-p)*t)
random.seed(7); worst = 0
for _ in range(300):
    p = mpf(random.uniform(2.001, 2.546)); t = mpf(10)**random.uniform(-9, -1.3)
    s = 1-t
    lhs = Wdef(p, s)*s**3; rhs = Qg(p, t)
    worst = max(worst, abs(lhs-rhs)/abs(lhs))
print("worst relative discrepancy over 300 random points:", mp.nstr(worst, 3))
