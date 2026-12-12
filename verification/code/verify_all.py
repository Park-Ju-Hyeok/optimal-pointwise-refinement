"""Young-Holder-Minkowski 중간보고서 v3 통합 검증 코드 (mpmath, sympy 필요).
 python3 verify_all.py <모드>
  xcheck : ∂_pN 해석식 vs 유한차분                       (보고서 6.3)
  H      : M_p=cH 항등식, H'>0 격자, H'>=x^r-1 반례        (6.1)
  a      : 7.2절 하한 L>0 수치 점검
  c      : 7.3절 ∂_r∂_δ²Δ>0 on δ∈[0,0.7], r∈[0,1]        (구간산술)
  mid    : 7.4절 p∈[3,4], s∈[0.05,0.6] 에서 ∂_pN>0        (구간산술)
  cbar   : 8.3절 (r+2)δ0^r - C̄ > 0                         (구간산술)
  z      : 8.3절 Z<0 on δ∈[0.0753,0.25], r∈[r_α,-0.15]     (구간산술)
  q2     : 8.2절 ∂_r∂_δ²Δ>0 on δ∈[0,0.7], r∈[-0.15,0]      (구간산술)
  dir    : 8.4절 p∈[2.54,2.85], s∈[0.05,0.8] 에서 N<0       (구간산술, 약 4분)
  dp     : 8.4절 p∈[2.85,3], s∈[0.05,0.6] 에서 ∂_pN>0       (구간산술)
 모든 구간산술 결과는 mpmath iv 구현에 대한 신뢰를 전제한다.
"""
import sys
import sympy as sp
from mpmath import mp, mpf, iv, diff

# ---------------- 정의 ----------------
def N_exact(p, s):
    p = mpf(p); s = mpf(s)
    B = 2**(p-1) - 1
    F = lambda x: ((1+x)**p + (1-x)**p)/2 - 1 - B*x**p
    return s*(1-s)*diff(F, s) - (2-3*s)*F(s)

def W_iv(p, s):
    """W = (∂_pN)/(s^3 (1-s)^2), p,s 는 iv 구간."""
    one = iv.mpf(1)
    a = one+s; b = one-s
    la, lb, ls = iv.log(a), iv.log(b), iv.log(s)
    ap, bp, ap1, bp1 = a**p, b**p, a**(p-1), b**(p-1)
    sp_, sp1 = s**p, s**(p-1)
    P2 = iv.mpf(2)**(p-1); B = P2-1; ln2 = iv.log(iv.mpf(2))
    dF = (ap*la + bp*lb)/2 - P2*ln2*sp_ - B*sp_*ls
    dFp = ((ap1-bp1)/2 + p*(ap1*la - bp1*lb)/2
           - B*sp1 - p*P2*ln2*sp1 - p*B*sp1*ls)
    return (s*(1-s)*dFp - (2-3*s)*dF)/(s**3*(1-s)**2)

def WN_iv(p, s):
    """N/(s^3 (1-s)^2) (구간)."""
    a = 1+s; b = 1-s; B = iv.mpf(2)**(p-1)-1
    F = (a**p+b**p)/2 - 1 - B*s**p
    Fp = p*(a**(p-1)-b**(p-1))/2 - p*B*s**(p-1)
    return (s*b*Fp-(2-3*s)*F)/(s**3*b**2)

def split_box(a, b, c, d):
    if (d-c)/max(c, 1e-3) > (b-a)/max(a, 1) or (b-a) < 1e-9:
        m = (c+d)/2; return [(a, b, c, m), (a, b, m, d)]
    m = (a+b)/2; return [(a, m, c, d), (m, b, c, d)]

def check_box(p0, p1, s0, s1, maxbox=400000):
    """∂_pN>0 (W 하한>0) 상자 검증."""
    iv.dps = 30
    st = [(p0, p1, s0, s1)]; n = 0
    while st:
        a, b, c, d = st.pop(); n += 1
        if n > maxbox: return n, 'LIMIT'
        if W_iv(iv.mpf([a, b]), iv.mpf([c, d])).a > 0: continue
        if (d-c) < 1e-9 and (b-a) < 1e-9: return n, ('FAIL', (a, b, c, d))
        st += split_box(a, b, c, d)
    return n, 'OK'

def check_boxN(p0, p1, s0, s1, maxbox=3000000):
    """N<0 (WN 상한<0) 상자 검증."""
    iv.dps = 30
    st = [(p0, p1, s0, s1)]; n = 0
    while st:
        a, b, c, d = st.pop(); n += 1
        if n > maxbox: return n, 'LIMIT'
        if WN_iv(iv.mpf([a, b]), iv.mpf([c, d])).b < 0: continue
        if (d-c) < 1e-9 and (b-a) < 1e-9: return n, ('FAIL', (a, b, c, d))
        st += split_box(a, b, c, d)
    return n, 'OK'

# ---------------- Δ 와 Ã (7.3, 8.2) ----------------
_d, _r = sp.symbols('d r')
_At = (((_r+1)*_d+1)*((2+_d)**(_r+3)-2*(1+_d)**(_r+3)-2**(_r+3)+2)
       - (_r+3)*(1+_d)*_d*((2+_d)**(_r+2)-2*(1+_d)**(_r+2)))
_Q = sp.diff(_At-2*_d**3*(1+_d), _d, 2, _r, 1)       # ∂_r ∂_δ² Δ
_fQ = sp.lambdify((_d, _r), _Q, modules=[{'log': iv.log, 'exp': iv.exp}, 'mpmath'])

def check_Q(dmax, r0, r1):
    iv.dps = 30
    def ok(d0, d1, a0, a1, k=0):
        v = _fQ(iv.mpf([d0, d1]), iv.mpf([a0, a1]))
        if v.a > 0: return 1
        assert k < 40, ('FAIL', d0, d1, a0, a1)
        if d1-d0 >= a1-a0:
            m = (d0+d1)/2; return ok(d0, m, a0, a1, k+1)+ok(m, d1, a0, a1, k+1)
        m = (a0+a1)/2; return ok(d0, d1, a0, m, k+1)+ok(d0, d1, m, a1, k+1)
    return ok(0, dmax, r0, r1)

# ---------------- 급수 Z (8.3) ----------------
K = 14
RA = -0.4546132430834319      # ≈ α-3 (끝점 여유; d2<=0 은 해석 증명)
def coeffs(r):
    q = r+3
    def binom(qq):
        c = [iv.mpf(1)]
        for k in range(1, K+2): c.append(c[-1]*(qq-(k-1))/k)
        return c
    c1, c2 = binom(q), binom(q-1)
    P1 = [iv.mpf(0)]+[iv.mpf(2)**(q-k)*c1[k]-2*c1[k] for k in range(1, K+1)]
    P2 = [iv.mpf(2)**(q-1)-2]+[iv.mpf(2)**(q-1-k)*c2[k]-2*c2[k] for k in range(1, K+1)]
    a = []
    for k in range(K+1):
        v = P1[k] + ((r+1)*P1[k-1] if k >= 1 else 0)
        t = (P2[k-1] if k >= 1 else 0) + (P2[k-2] if k >= 2 else 0)
        a.append(v-(r+3)*t)
    return a
TAIL = lambda dm: 71*dm**(K-1)/(1-dm)       # |a_k|<=71 (|C(q,k)|<=3, q∈[2.5,3])
def Zfun(d, r):
    a = coeffs(r); s = iv.mpf(0)
    for k in range(K, 1, -1): s = s*d+a[k]
    t = TAIL(float(d.b)); s += iv.mpf([-t, t])
    return s - d**(r+1)*(r+2+2*d)

# ---------------- 모드별 실행 ----------------
def xcheck():
    mp.dps = 40; iv.dps = 30
    for p, s in [(4,0.5),(3.5,0.07),(5.5,0.92),(2.9,0.3),(12,0.95)]:
        fd = diff(lambda q: N_exact(q, mpf(s)), mpf(p))/(mpf(s)**3*(1-mpf(s))**2)
        w = W_iv(iv.mpf(p), iv.mpf(s)).mid
        print(f"p={p} s={s}  finite-diff={mp.nstr(fd,20)}  analytic={mp.nstr(w,20)}")

def Hparts(p, x):
    p = mpf(p); x = mpf(x); r = p-3
    T = lambda y: ((y+1)**(r+3)+(y-1)**(r+3)-2*y**(r+3))/((r+1)*(r+2)*(r+3))
    Phi = T(x)-T(mpf(1))
    g = ((x+1)**(r+2)+(x-1)**(r+2)-2*x**(r+2))/((r+1)*(r+2))
    gp = ((x+1)**(r+1)+(x-1)**(r+1)-2*x**(r+1))/(r+1)
    H = (r*(x-1)+x)*Phi - x*(x-1)*g
    Hp = (r+1)*Phi + (r-1)*(x-1)*g - x*(x-1)*gp
    return H, Hp, p*(p-1)*(p-2)/2

def M_direct(p, x):
    p = mpf(p); x = mpf(x)
    J = ((x+1)**p+(x-1)**p)/2 - x**p
    J1 = 2**(p-1)-1
    Jp = p/2*((x+1)**(p-1)+(x-1)**(p-1)-2*x**(p-1))
    return (J-J1)*((p-2)*x-(p-3)) - x*(x-1)*Jp

def run_H():
    mp.dps = 300
    print("M_p/(c H) 항등식:")
    for p in [4.5, 20.5, 35, 100]:
        for x in ['1.01','1.5','3','30','1000']:
            H, Hp, c = Hparts(p, x)
            print(f"  p={p} x={x}: {mp.nstr(M_direct(p,x)/(c*H),12)}")
    mp.dps = 60
    print("r<0 에서도 항등식 (p=2.6, 2.9):")
    for p in [2.6, 2.9]:
        for x in ['1.01','1.5','3']:
            H, Hp, c = Hparts(p, x)
            print(f"  p={p} x={x}: {mp.nstr(M_direct(p,x)/(c*H),12)}")

def run_a():
    mp.dps = 40
    for p in [3.0001, 3.01, 3.5, 4, 6, 20, 50]:
        for s in [1e-4, 1e-2, 0.05]:
            p_, s_ = mpf(p), mpf(s); r = p_-3; B = 2**(p_-1)-1
            L = p_*(p_-1)/2 - B*s_**r*(1+r*(1-s_))
            print("p>3 ", p, s, "L>0:", L > 0)
    for p in [2.5454, 2.6, 2.8, 2.99]:
        for s in [1e-4, 1e-2, 0.05]:
            p_, s_ = mpf(p), mpf(s); r = p_-3; B = 2**(p_-1)-1
            L = p_*(p_-1)/2 - B*s_**r*(1+r*(1-s_))
            print("p<3 ", p, s, "L<0:", L < 0)

def run_c(): print("c 상자:", check_Q(0.7, 0, 1))
def run_q2(): print("q2 상자:", check_Q(0.7, -0.15, 0))
def run_mid():
    for b in [(3,4,0.05,0.1),(3,4,0.1,0.3),(3,4,0.3,0.6)]: print("mid", b, check_box(*b))
def run_dp():
    for b in [(2.85,3,0.05,0.1),(2.85,3,0.1,0.3),(2.85,3,0.3,0.6)]: print("dp", b, check_box(*b))
def run_dir():
    for b in [(2.54,2.8,0.05,0.3),(2.54,2.8,0.3,0.8),(2.8,2.85,0.05,0.3),(2.8,2.85,0.3,0.8)]:
        print("dir", b, check_boxN(*b), flush=True)
def run_cbar():
    iv.dps = 30; d0 = 0.0753
    def Cb(rI):
        a = coeffs(rI); s = iv.mpf(0)
        for k in range(3, K+1): s += abs(a[k])*iv.mpf(d0)**(k-3)
        return s+TAIL(d0)/d0
    def ch(r0, r1, k=0):
        rI = iv.mpf([r0, r1]); m = (rI+2)*iv.mpf(d0)**rI-Cb(rI)
        if m.a > 0: return 1
        assert k < 30, (r0, r1, m)
        mid = (r0+r1)/2; return ch(r0, mid, k+1)+ch(mid, r1, k+1)
    print("cbar 상자:", ch(RA, -0.15))
def run_z():
    iv.dps = 30
    st = [(0.0753, 0.25, RA, -0.15)]; n = 0
    while st:
        a, b, c, e = st.pop(); n += 1
        if Zfun(iv.mpf([a, b]), iv.mpf([c, e])).b < 0: continue
        assert b-a > 1e-12, ('FAIL', a, b, c, e)
        if (b-a)/0.1 > (e-c)/0.3: m = (a+b)/2; st += [(a, m, c, e), (m, b, c, e)]
        else: m = (c+e)/2; st += [(a, b, c, m), (a, b, m, e)]
    print("z 상자:", n)

MODES = {"xcheck": xcheck, "H": run_H, "a": run_a, "c": run_c, "mid": run_mid,
         "cbar": run_cbar, "z": run_z, "q2": run_q2, "dir": run_dir, "dp": run_dp}
if __name__ == "__main__":
    w = sys.argv[1] if len(sys.argv) > 1 else "xcheck"
    if w == "all":
        for f in MODES.values(): f()
    else: MODES[w]()
