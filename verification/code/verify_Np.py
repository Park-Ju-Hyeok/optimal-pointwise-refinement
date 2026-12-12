"""
Young-Holder-Minkowski 중간 보고서 (통합본) 검증 코드.
 사용법:  python3 verify_Np.py [xcheck|iv|H|all]
  xcheck : 해석적 dN/dp 식을 원래 N_p의 p-미분(유한차분)과 대조
  iv     : mpmath.iv 구간 산술로 W=dN/dp/(s^3(1-s)^2) > 0 상자 검증
  H      : M_p = c*H 항등식 수치 대조, H'>0 격자 점검, H' >= x^r-1 반례 점검
 모든 결과는 [수치]/[구간산술] 등급이며 증명이 아니다.
"""
import sys
from mpmath import mp, mpf, iv, diff, log, quad

# ---------- 정의 ----------
def N_exact(p, s):
    p = mpf(p); s = mpf(s)
    B = 2**(p-1) - 1
    F = lambda x: ((1+x)**p + (1-x)**p)/2 - 1 - B*x**p
    return s*(1-s)*diff(F, s) - (2-3*s)*F(s)

def W_iv(p, s):
    """W = (dN/dp)/(s^3 (1-s)^2), p,s는 iv 구간."""
    one = iv.mpf(1)
    a = one+s; b = one-s
    la, lb, ls = iv.log(a), iv.log(b), iv.log(s)
    ap, bp, ap1, bp1 = a**p, b**p, a**(p-1), b**(p-1)
    sp, sp1 = s**p, s**(p-1)
    P2 = iv.mpf(2)**(p-1); B = P2-1; ln2 = iv.log(iv.mpf(2))
    dF  = (ap*la + bp*lb)/2 - P2*ln2*sp - B*sp*ls
    dFp = ((ap1-bp1)/2 + p*(ap1*la - bp1*lb)/2
           - B*sp1 - p*P2*ln2*sp1 - p*B*sp1*ls)
    return (s*(1-s)*dFp - (2-3*s)*dF)/(s**3*(1-s)**2)

# ---------- 1) 식 검증 ----------
def xcheck():
    mp.dps = 40; iv.dps = 30
    for p, s in [(4,0.5),(3.5,0.07),(5.5,0.92),(2.9,0.3),(12,0.95)]:
        fd = diff(lambda q: N_exact(q, mpf(s)), mpf(p))/(mpf(s)**3*(1-mpf(s))**2)
        w = W_iv(iv.mpf(p), iv.mpf(s)).mid
        print(f"p={p} s={s}  finite-diff={mp.nstr(fd,20)}  analytic={mp.nstr(w,20)}")

# ---------- 2) 구간 산술 ----------
def check_box(p0, p1, s0, s1, maxbox=400000):
    iv.dps = 30
    stack = [(p0,p1,s0,s1)]; n = 0
    while stack:
        a,b,c,d = stack.pop(); n += 1
        if n > maxbox: return n, 'LIMIT'
        v = W_iv(iv.mpf([a,b]), iv.mpf([c,d]))
        if v.a > 0: continue
        if (d-c) < 1e-9 and (b-a) < 1e-9: return n, ('FAIL', (a,b,c,d))
        if (d-c)/max(c,1e-3) > (b-a)/max(a,1) or (b-a) < 1e-9:
            m = (c+d)/2; stack += [(a,b,c,m),(a,b,m,d)]
        else:
            m = (a+b)/2; stack += [(a,m,c,d),(m,b,c,d)]
    return n, 'OK'

BOXES_NEW = [(4,6,0.05,0.1),(6,10,0.05,0.1),(10,20,0.05,0.1),
             (4,6,0.9,0.93),(6,10,0.9,0.93),(10,20,0.9,0.93)]
def run_iv():
    for b in BOXES_NEW: print(b, check_box(*b), flush=True)

# ---------- 3) H 표현 ----------
def Hparts(p, x):
    p = mpf(p); x = mpf(x); r = p-3
    T = lambda y: ((y+1)**(r+3)+(y-1)**(r+3)-2*y**(r+3))/((r+1)*(r+2)*(r+3))
    Phi = T(x)-T(mpf(1))
    g  = ((x+1)**(r+2)+(x-1)**(r+2)-2*x**(r+2))/((r+1)*(r+2))
    gp = ((x+1)**(r+1)+(x-1)**(r+1)-2*x**(r+1))/(r+1)
    H  = (r*(x-1)+x)*Phi - x*(x-1)*g
    Hp = (r+1)*Phi + (r-1)*(x-1)*g - x*(x-1)*gp
    return H, Hp, p*(p-1)*(p-2)/2

def M_direct(p, x):
    p = mpf(p); x = mpf(x)
    J  = ((x+1)**p+(x-1)**p)/2 - x**p
    J1 = 2**(p-1)-1
    Jp = p/2*((x+1)**(p-1)+(x-1)**(p-1)-2*x**(p-1))
    return (J-J1)*((p-2)*x-(p-3)) - x*(x-1)*Jp

def run_H():
    mp.dps = 300
    print("M_p/(c H) 항등식:")
    for p in [4.5, 20.5, 35, 100]:
        for x in ['1.01','1.5','3','30','1000']:
            H,Hp,c = Hparts(p,x)
            print(f"  p={p} x={x}: {mp.nstr(M_direct(p,x)/(c*H),12)}")
    neg = 0; mn = None
    for p in [3.01,3.2,3.5,4.5,5.5,7.3,12.5,20.5,35,100,300]:
        r = mpf(p)-3
        for k in range(1,50):
            x = 1+mpf(k)**2/200 if k < 40 else mpf(10)**(k-33)
            H,Hp,c = Hparts(p,x)
            rel = Hp/x**r
            if mn is None or rel < mn[0]: mn = (rel,p,x)
            if rel <= 0: neg += 1
    print("H'>0 격자 점검: 비양수 점", neg, " min H'/x^r =", mp.nstr(mn[0],6), "at p,x=", mn[1], mp.nstr(mn[2],6))
    bad = 0
    for p in [3.2,3.5,4.5,5.5,7.3,12.5,20.5,35,100]:
        r = mpf(p)-3
        for k in range(1,50):
            x = 1+mpf(k)**2/200 if k < 40 else mpf(10)**(k-33)
            H,Hp,c = Hparts(p,x)
            if Hp-(x**r-1) < 0: bad += 1
    print("H' >= x^r-1 위반 횟수(반례 존재 → 이 추측은 거짓):", bad)

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("xcheck","all"): xcheck()
    if what in ("iv","all"): run_iv()
    if what in ("H","all"): run_H()
