# verify13_exact.py -- section 13 of the report, with exact rational box endpoints.
#  * every box is  arb(a).union(arb(b))  with a,b exact fmpq  (encloses the real interval [a,b])
#  * region boundaries are exact rationals shared by both neighbouring regions
#  * no float ever enters a proof obligation (floats are used only to *choose* a,b)
#  * constants such as 19/20 are built as arb(19)/20, series coefficients by arb recursion,
#    p-derivatives of series coefficients by a tiny dual-number class (no sympy rationals)
# usage:  python3 verify13_exact.py <task> [args]     (tasks listed at the bottom)
import sys, time, math
import sympy as sp
from flint import arb, fmpq, ctx
ctx.prec = 160
Q = fmpq
def A(x): return arb(x)
def I(a, b): return arb(a).union(arb(b))
LOG = {'log': lambda x: arb(x).log(), 'exp': lambda x: arb(x).exp()}
neg = lambda v: v < 0
pos = lambda v: v > 0

# ------------------------------------------------------------------ symbolic W, V and derivatives
p, s = sp.symbols('p s')
B_ = 2**(p-1) - 1
F_ = ((1+s)**p + (1-s)**p)/2 - 1 - B_*s**p
N_ = s*(1-s)*sp.diff(F_, s) - (2-3*s)*F_
W_ = N_/(s**3*(1-s)**2)
dW_ = sp.diff(W_, s); V_ = sp.diff(W_, p); dV_ = sp.diff(V_, s)
def mk(e): return [sp.lambdify((p, s), x, modules=[LOG]) for x in (e, sp.diff(e, p), sp.diff(e, s))]
G = {'W': mk(W_), 'dW': mk(dW_), 'V': mk(V_), 'dV': mk(dV_)}

def mv(name, pa, pb, sa, sb):                       # mean-value form on the box [pa,pb]x[sa,sb]
    e, ep, es = G[name]
    P, S = I(pa, pb), I(sa, sb)
    pm, sm = A((pa+pb)/2), A((sa+sb)/2)
    return e(pm, sm) + ep(P, S)*(P-pm) + es(P, S)*(S-sm)

def ok(name, pa, pb, sa, sb, test, k=0, maxk=60):
    v = mv(name, pa, pb, sa, sb)
    if test(v): return 1
    if k >= maxk: raise Exception(('FAIL', name, str(pa), str(pb), str(sa), str(sb)))
    if (sb-sa) >= (pb-pa)*5:
        m = (sa+sb)/2
        return ok(name, pa, pb, sa, m, test, k+1, maxk) + ok(name, pa, pb, m, sb, test, k+1, maxk)
    m = (pa+pb)/2
    return ok(name, pa, m, sa, sb, test, k+1, maxk) + ok(name, m, pb, sa, sb, test, k+1, maxk)

def sstar(pv):                                      # float only, used to choose a,b
    B = 2**(pv-1)-1
    Wf = lambda x: x*(1-x)*(pv*((1+x)**(pv-1)-(1-x)**(pv-1))/2-pv*B*x**(pv-1))-(2-3*x)*(((1+x)**pv+(1-x)**pv)/2-1-B*x**pv)
    l, h = 0.5, 0.9999999
    for _ in range(60):
        m = (l+h)/2
        if Wf(m) < 0: l = m
        else: h = m
    return l

def band(pa, pb, smin, smax, names=('W', 'dW'), a=None, b=None):
    """(1) names[0]<0 on [smin,a], (2) names[1]>0 on [a,b], (3) names[0]>0 on [b,smax]  (all exact rationals)"""
    if a is None: a = max(Q(math.floor((sstar(float(pa))-0.01)*10000), 10000), smin+Q(1, 100))
    if b is None: b = min(Q(math.ceil((sstar(float(pb))+0.01)*10000), 10000), smax-Q(1, 200))
    t = time.time()
    n1 = ok(names[0], pa, pb, smin, a, neg)
    n2 = ok(names[1], pa, pb, a, b, pos)
    n3 = ok(names[0], pa, pb, b, smax, pos)
    print(f"  p[{pa},{pb}] a={a} b={b} boxes {n1},{n2},{n3} OK {time.time()-t:.0f}s", flush=True)
    return n1, n2, n3

# ------------------------------------------------------------------ 13.3  middle band
def task_band(which):
    smin = Q(1, 20)
    if which == 'B1': pts = [Q(201+i, 100) for i in range(5)]; smax = Q(99, 100)         # [2.01,2.05] step 1/100
    if which == 'B2a': pts = [Q(205, 100)+Q(i, 40) for i in range(0, 7)]; smax = Q(99, 100)    # [2.05,2.20]
    if which == 'B2b': pts = [Q(205, 100)+Q(i, 40) for i in range(6, 11)]; smax = Q(99, 100)   # [2.20,2.30]
    if which == 'B2c': pts = [Q(205, 100)+Q(i, 40) for i in range(10, 12)]; smax = Q(99, 100)  # [2.30,2.325]
    if which == 'B2d': pts = [Q(205, 100)+Q(i, 40) for i in range(11, 13)]; smax = Q(99, 100)  # [2.325,2.35]
    if which == 'B3a': pts = [Q(235, 100), Q(235, 100)+Q(1, 40)]; smax = Q(199, 200)
    if which == 'B3b': pts = [Q(235, 100)+Q(1, 40), Q(240, 100)]; smax = Q(199, 200)
    for pa, pb in zip(pts[:-1], pts[1:]): band(pa, pb, smin, smax)

# ------------------------------------------------------------------ series coefficients (arb recursion)
K = 16
def coeffs(P):
    B = arb(2)**(P-1) - 1
    a = [arb(0)]; c = arb(1)
    for k in range(1, K+3):
        c = c*(P-(k-1))/k
        a.append(c*(-1)**k*(arb(2)**(P-1-k) - B))
    return [None, None] + [(1-k)*a[k] + (k-4)*a[k-1] for k in range(2, K+2)]    # n[2..K+1]

class Dual:                                            # value + d/dp, in arb
    def __init__(s_, v, d): s_.v, s_.d = v, d
    def __add__(a, b):
        b = b if isinstance(b, Dual) else Dual(arb(b), arb(0)); return Dual(a.v+b.v, a.d+b.d)
    __radd__ = __add__
    def __sub__(a, b):
        b = b if isinstance(b, Dual) else Dual(arb(b), arb(0)); return Dual(a.v-b.v, a.d-b.d)
    def __rsub__(a, b): return Dual(arb(b), arb(0)) - a
    def __mul__(a, b):
        b = b if isinstance(b, Dual) else Dual(arb(b), arb(0)); return Dual(a.v*b.v, a.d*b.v + a.v*b.d)
    __rmul__ = __mul__
    def __truediv__(a, k): return Dual(a.v/k, a.d/k)
def pow2(P, c):                                        # 2^(p-c) with derivative ln2*2^(p-c)
    v = arb(2)**(P-c); return Dual(v, v*arb(2).log())
def dcoeffs(P):                                        # n_k and d n_k / dp
    pv = Dual(P, arb(1)); B = pow2(P, 1) - 1
    a = [Dual(arb(0), arb(0))]; c = Dual(arb(1), arb(0))
    for k in range(1, K+3):
        c = c*(pv - (k-1))/k
        a.append(c*(-1)**k*(pow2(P, 1+k) - B))
    return [None, None] + [(1-k)*a[k] + (k-4)*a[k-1] for k in range(2, K+2)]

# ------------------------------------------------------------------ 13.5  s -> 1 tail, p in [pa,pb], t<=t0
def Qlow(P, t0):
    n = coeffs(P); T = arb(0).union(A(t0)); s_ = arb(0)
    for k in range(2, K+1): s_ += n[k]*T**(k-2)
    tail = sum(6*k*A(t0)**(k-2) for k in range(K+1, K+60)) + arb(10)**(-30)
    return s_ + arb(0, 1)*tail
def gfun(P, t0): return A(t0)**(P-2)/2*((P-1) + (3-P)*A(t0))
def tail_cover(pa, pb, t0, k=0):
    P = I(pa, pb)
    if (Qlow(P, t0) - gfun(P, t0)) > 0: return 1
    assert k < 40, ('tail FAIL', str(pa), str(pb))
    m = (pa+pb)/2; return tail_cover(pa, m, t0, k+1) + tail_cover(m, pb, t0, k+1)
def task_tail135():
    print("13.5 tail  p[2.01,2.35] t<=1/100 :", tail_cover(Q(201, 100), Q(235, 100), Q(1, 100)))
    print("13.5 tail  p[2.35,2.40] t<=1/200 :", tail_cover(Q(235, 100), Q(240, 100), Q(1, 200)))

# ------------------------------------------------------------------ 13.4  s <= 1/20
def task_small_s():
    c, r = sp.symbols('c r')
    L = p*(p-1)/2 - (2**(p-1)-1)*(1 + c*(p-3))*20**(3-p)               # c = 19/20 passed as arb
    f = sp.lambdify((p, c), L, modules=[LOG]); df = sp.lambdify((p, c), sp.diff(L, p), modules=[LOG])
    cc = arb(19)/20
    print("L(2) =", f(arb(2), cc), " (must contain only 0)")
    def cov(fun, a, b, test, k=0):
        v = fun(I(a, b), cc)
        if test(v): return 1
        assert k < 50, ('FAIL', str(a), str(b)); m = (a+b)/2
        return cov(fun, a, m, test, k+1) + cov(fun, m, b, test, k+1)
    print("13.4  L' < 0 on [2, 2.37]      :", cov(df, Q(2), Q(237, 100), neg), "boxes")
    print("13.4  L  < 0 on [2.37, 2.5454] :", cov(f, Q(237, 100), Q(25454, 10000), neg), "boxes")

# ------------------------------------------------------------------ 13.7  near alpha, 13.8 near 2
PHI = Q(254539, 100000)                                 # rational upper bound for alpha
def task_alpha_check():
    H = lambda x: x - 5 + (11 - 3*x)*arb(2)**(x-3)
    print("H(2.5453) =", H(arb(Q(25453, 10000))), "  (<0)    H(2.54539) =", H(arb(PHI)), "  (>0 => alpha < 2.54539)")
def ab_check(pa, pb, t0):
    P = I(pa, pb); n = coeffs(P); q0hi = n[2].upper()
    T = arb(0).union(A(t0)); s_ = arb(0)
    for k in range(3, K+1): s_ += (k-2)*n[k]*T**(k-3)
    tail = sum(6*k*k*A(t0)**(k-3) for k in range(K+1, K+60)) + arb(10)**(-30)
    s_ = s_ + arb(0, 1)*tail
    qmin, qmax = s_.lower(), s_.upper()
    if not qmin > 0: return False
    kappa = (P-2)/(qmax - (P-2)*qmin)
    okT = (q0hi**(3-P)) < (P-1)/2*kappa**(P-2)/(1 + qmax*kappa)
    okt0 = (q0hi + qmax*A(t0)) < (P-1)/2*A(t0)**(P-2)
    return bool(okT) and bool(okt0)
def ab_cover(pa, pb, t0, k=0):
    if ab_check(pa, pb, t0): return 1
    assert k < 30, ('FAIL', str(pa), str(pb)); m = (pa+pb)/2
    return ab_cover(pa, m, t0, k+1) + ab_cover(m, pb, t0, k+1)
def task_alpha():
    task_alpha_check()
    print("13.7 (a)(b)  p[2.4,2.54539], t0=1/20 :", ab_cover(Q(24, 10), PHI, Q(1, 20)), "p-boxes")
    pts = [Q(24, 10)+Q(i, 40) for i in range(6)] + [PHI]; tot = 0
    for pa, pb in zip(pts[:-1], pts[1:]):
        n = ok('W', pa, pb, Q(1, 20), Q(19, 20), neg); tot += n
        print(f"13.7 (c)  p[{pa},{pb}] W<0 on s in [1/20,19/20]: {n} boxes", flush=True)
    print("13.7 (c) total", tot)

# ------------------------------------------------------------------ 13.8  p in (2, 2.01]
def task_p2():
    pa, pb = Q(2), Q(201, 100)
    band(pa, pb, Q(1, 20), Q(99, 100), names=('V', 'dV'), a=Q(9035, 10000), b=Q(9255, 10000))
    # tail t<=t0=1/100:  Phi >= -C*eps + (1-t0^eps)/2 - eps/2,   C >= sup |dQ/dp|, eps<=1/100
    P = I(pa, pb); t0 = Q(1, 100); tot = arb(0)
    nn = dcoeffs(P)
    for k in range(2, K+1): tot += abs(nn[k].d)*A(t0)**(k-2)
    tot += sum(62*k*k*A(t0)**(k-2) for k in range(K+1, K+80))
    C = tot.upper()
    eb = arb(Q(1, 100)); lhs = ((1 - A(t0)**eb)/eb).lower()
    print("13.8 tail: C <=", C, "   (1-t0^eb)/eb >=", lhs, "   2C+1 =", 2*C+1, "  OK" if lhs > 2*C+1 else "  FAIL")

if __name__ == "__main__":
    task = sys.argv[1]
    {'band': lambda: task_band(sys.argv[2]), 'tail135': task_tail135, 'small_s': task_small_s,
     'alpha': task_alpha, 'p2': task_p2}[task]()
