#!/usr/bin/env python3
"""Floating-point (mpmath, 40 digits) sanity checks for the constants in the paper.

NOT a certificate: this uses ordinary multiprecision arithmetic on grids,
not interval arithmetic. It only checks that the reported numbers are
consistent. Rigorous status is described in paper/main.tex, Section 8.
"""
from mpmath import mp, mpf, log, findroot, diff, re

mp.dps = 40

def B(p):  return 2 ** (p - 1) - 1
def F(p, s): return ((1 + s) ** p + (1 - s) ** p) / 2 - 1 - B(p) * s ** p
def K(p, s): return F(p, s) / (s ** 2 * (1 - s))
def D(p):  return p * (2 ** (p - 2) - 1)
def H(p):  return p - 5 + (11 - 3 * p) * 2 ** (p - 3)

def V0(s):
    return (((1 + s) ** 2 * log(1 + s) + (1 - s) ** 2 * log(1 - s)) / 2
            - 2 * log(2) * s ** 2 - s ** 2 * log(s))
def K0(s): return V0(s) / (s ** 2 * (1 - s))

def grid_min(p, n=4000):
    best = None
    for i in range(1, n):
        s = mpf(i) / n
        v = K(p, s)
        if best is None or v < best[0]:
            best = (v, s)
    return best

def main():
    alpha = findroot(H, 2.5454)
    print("alpha            =", alpha)
    print("H(2.5453), H(2.54539) =", mp.nstr(H(mpf("2.5453")), 5), mp.nstr(H(mpf("2.54539")), 5))

    # s0, c2
    s0 = re(findroot(lambda s: diff(K0, s), 0.9135))
    c2 = re(K0(s0))
    print("s0               =", s0)
    print("c2               =", c2)
    print("rho_* = c2/(2ln2)=", c2 / (2 * log(2)))

    print("\nClassification check (grid minimiser of K_p vs. formula in (0.2)):")
    print(f"{'p':>6} {'grid min K_p':>16} {'at s':>8} {'predicted C_p':>16}")
    for p in ["2.1", "2.3", "2.5", "2.5453867569", "2.7", "2.9", "3", "3.3", "3.7", "4", "5"]:
        p = mpf(p)
        v, s = grid_min(p)
        if p > 3:   pred = p * (p - 1) / 2
        elif p == 3: pred = mpf(3)
        elif p >= alpha: pred = D(p)
        else: pred = None
        pr = mp.nstr(pred, 10) if pred is not None else "K_p(s*)"
        print(f"{mp.nstr(p,7):>6} {mp.nstr(v,12):>16} {mp.nstr(s,5):>8} {pr:>16}")

    print("\nC_p/(p-2) as p->2+ (should approach c2 = %s):" % mp.nstr(c2, 10))
    for e in ["0.1", "0.01", "0.001"]:
        p = 2 + mpf(e)
        v, s = grid_min(p, 8000)
        print(f"  p-2={e:>6}:  {mp.nstr(v/mpf(e), 10)}   (s ~ {mp.nstr(s,6)})")

    print("\nrho(p) = C_p/D(p) for 2<p<3 (should be >= 0.974677):")
    worst = min((grid_min(2 + mpf(i) / 50, 2000)[0] / D(2 + mpf(i) / 50), 2 + mpf(i) / 50)
                for i in range(1, 50))
    print("  min over p-grid:", mp.nstr(worst[0], 10), "at p =", mp.nstr(worst[1], 4))

if __name__ == "__main__":
    main()
