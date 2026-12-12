"""v7: 7, 8절 구간산술 재실행 (바깥으로 둥글린 이진 끝점).
부록 A 의 verify_all.py 를 같은 디렉터리에 두고 실행: python3 verify_v7_dyadic.py <c|q2|cbar|z|mid|dp|dir0..dir3>
- 영역 끝점은 float(=정확한 이진 유리수)이고, 목표 영역을 덮도록 nextafter 로 바깥쪽 반올림했다 (0.05 는 아래로, 0.6, 0.7, 0.8, 2.85 는 위로, 2.54, 2.85(dp 하단), -0.15(q2 하단), RA 는 아래로).
- 하위 상자는 공유 float 끝점으로 쪼개므로 영역이 틈 없이 덮인다 (중점이 정확한 중점일 필요는 없다).
- 8.3 꼬리 상수는 float 연산 대신 구간산술로 계산한다 (TAIL 덮어쓰기).
- 전제: mpmath iv 의 바깥 반올림을 신뢰.
"""
import sys, math, time
import verify_all as V
from verify_all import *
dn=lambda x: math.nextafter(x,-math.inf); up=lambda x: math.nextafter(x,math.inf)
# rigorous (interval) tail constant instead of float arithmetic
V.TAIL = lambda dm: (71*iv.mpf(dm)**(V.K-1)/(1-iv.mpf(dm))).b
from mpmath import mp, mpf
mp.dps=40
RA=dn(V.RA)
alpha_r=mpf('2.5453867569165681529')-3
assert mpf(RA) < alpha_r, ("RA not below r_alpha", RA)
V.RA=RA
def t(f,*a):
    t0=time.time(); r=f(*a); print(r, f"{time.time()-t0:.1f}s", flush=True)
w=sys.argv[1]
if w=="c":  t(V.check_Q, up(0.7), 0, 1)
if w=="q2": t(V.check_Q, up(0.7), dn(-0.15), 0)
if w=="cbar": V.run_cbar()
if w=="z":
    # same as run_z but with RA patched
    V.run_z()
if w=="mid":
    for b in [(3,4,dn(0.05),0.1),(3,4,0.1,0.3),(3,4,0.3,up(0.6))]: print("mid",b,V.check_box(*b),flush=True)
if w=="dp":
    for b in [(dn(2.85),3,dn(0.05),0.1),(dn(2.85),3,0.1,0.3),(dn(2.85),3,0.3,up(0.6))]: print("dp",b,V.check_box(*b),flush=True)
if w.startswith("dir"):
    i=int(w[3:])
    B=[(dn(2.54),2.8,dn(0.05),0.3),(dn(2.54),2.8,0.3,up(0.8)),(2.8,up(2.85),dn(0.05),0.3),(2.8,up(2.85),0.3,up(0.8))]
    t0=time.time(); print("dir",i,B[i],V.check_boxN(*B[i]), f"{time.time()-t0:.0f}s",flush=True)
if w=="dirsplit":
    # custom: argv[2:6] = p0 p1 s0 s1 as python float literals
    b=tuple(float(x) for x in sys.argv[2:6]); t0=time.time()
    print("dirsplit",b,V.check_boxN(*b), f"{time.time()-t0:.0f}s",flush=True)
