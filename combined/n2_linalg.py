"""Exact linear algebra for extremal N=2 elliptic genera.
For each index m: build the polar coefficients of the basis E4^a E6^b phi_{-2,1}^c phi_{0,1}^{m-c}
of weak Jacobi forms of weight 0 and index m, and of the extremal polar polynomial (spectral-flowed
N=2 vacuum).  Rank of (A|b) modulo p decides non-existence; for the admissible levels the system
is solved over Q and the q^1 coefficients are printed.  Run: python3 n2_linalg.py [MMAX]"""
import sys, time
from fractions import Fraction
MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 41
PR = 33554393
# bivariate truncated series: dict n -> dict l -> coeff, n in [0, Q]
def bmul(A, B, Q):
    C = {}
    for n1, row1 in A.items():
        for n2, row2 in B.items():
            n = n1+n2
            if n > Q: continue
            r = C.setdefault(n, {})
            for l1, c1 in row1.items():
                for l2, c2 in row2.items():
                    r[l1+l2] = r.get(l1+l2, 0)+c1*c2
    return {n: {l: c for l, c in r.items() if c} for n, r in C.items()}
def qonly(coeffs): return {n: {0: c} for n, c in enumerate(coeffs) if c}
def sigma(k, n): return sum(d**k for d in range(1, n+1) if n % d == 0)
def build(Q):
    one = {0: {0: 1}}
    # F = prod (1-q^n y)^2 (1-q^n/y)^2 / (1-q^n)^4
    F = dict(one)
    for n in range(1, Q+1):
        fac = {0: {0: 1}, n: {1: -1}}; fac2 = {0: {0: 1}, n: {-1: -1}}
        for _ in range(2):
            F = bmul(F, fac, Q); F = bmul(F, fac2, Q)
        inv = [0]*(Q+1); inv[0] = 1
        for i in range(n, Q+1): inv[i] += inv[i-n]
        geo = qonly(inv)
        for _ in range(4): F = bmul(F, geo, Q)
    pm2 = bmul({0: {1: 1, 0: -2, -1: 1}}, F, Q)
    # phi_{0,1} = 12[(1/12 + sum_{n>=1} sum_{d|n} d (y^d-2+y^-d) q^n) phi_{-2,1} + F]
    P = {0: {}}
    for n in range(1, Q+1):
        r = {}
        for d in range(1, n+1):
            if n % d == 0:
                r[d] = r.get(d, 0)+d; r[-d] = r.get(-d, 0)+d; r[0] = r.get(0, 0)-2*d
        P[n] = r
    t = bmul(P, pm2, Q)
    p01 = {}
    for n in range(Q+1):
        r = {}
        for l, c in pm2.get(n, {}).items(): r[l] = r.get(l, 0)+c        # 12 * (1/12) phi_{-2,1}
        for l, c in t.get(n, {}).items(): r[l] = r.get(l, 0)+12*c
        for l, c in F.get(n, {}).items(): r[l] = r.get(l, 0)+12*c
        p01[n] = {l: c for l, c in r.items() if c}
    E4 = qonly([1]+[240*sigma(3, n) for n in range(1, Q+1)])
    E6 = qonly([1]+[-504*sigma(5, n) for n in range(1, Q+1)])
    return pm2, p01, E4, E6
pm2_, p01_, _, _ = build(2)
assert p01_[0] == {1: 1, 0: 10, -1: 1} and p01_[1] == {2: 10, 1: -64, 0: 108, -1: -64, -2: 10}, p01_[1]
def W(m, Q):
    one = {0: {m: 1}}
    Wm = bmul(one, {0: {0: 1}, 1: {0: -1}}, Q)
    for n in range(1, Q+1):
        if n+1 <= Q: Wm = bmul(Wm, {0: {0: 1}, n+1: {1: -1}}, Q)
        Wm = bmul(Wm, {0: {0: 1}, n: {-1: -1}}, Q)
        inv = [0]*(Q+1); inv[0] = 1
        for i in range(n, Q+1): inv[i] += inv[i-n]
        Wm = bmul(Wm, qonly(inv), Q); Wm = bmul(Wm, qonly(inv), Q)
    return Wm
def rank_mod(M, p):
    M = [[x % p for x in row] for row in M]; r = 0
    rows, cols = len(M), len(M[0])
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c]), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p-2, p)
        M[r] = [x*inv % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x-f*y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r
def solve_Q(A, b):
    rows, cols = len(A), len(A[0])
    M = [[Fraction(x) for x in A[i]]+[Fraction(b[i])] for i in range(rows)]; r = 0; pivc = []
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        M[r] = [x/M[r][c] for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [x-f*y for x, y in zip(M[i], M[r])]
        pivc.append(c); r += 1
    if any(M[i][cols] != 0 for i in range(r, rows)): return None
    x = [Fraction(0)]*cols
    for i, c in enumerate(pivc): x[c] = M[i][cols]
    return x
t0 = time.time()
levels = list(range(1, MMAX+1))
results = {}
for m in levels:
    Q = m//4+1
    pm2, p01, E4, E6 = build(Q)
    polar = [(l, n) for l in range(1, m+1) for n in range(0, Q+1) if 4*m*n-l*l < 0]
    # powers
    powA = [{0: {0: 1}}]; powB = [{0: {0: 1}}]
    for _ in range(m): powA.append(bmul(powA[-1], pm2, Q)); powB.append(bmul(powB[-1], p01, Q))
    basis = []
    for c in range(m+1):
        for a in range(0, c//2+1):
            if (2*c-4*a) % 6 == 0:
                b = (2*c-4*a)//6
                e = {0: {0: 1}}
                for _ in range(a): e = bmul(e, E4, Q)
                for _ in range(b): e = bmul(e, E6, Q)
                basis.append(bmul(bmul(e, powA[c], Q), powB[m-c], Q))
    jm = len(basis)
    A = [[bas.get(n, {}).get(l, 0) for bas in basis] for (l, n) in polar]
    Wm = W(m, Q)
    bvec = [Wm.get(n, {}).get(l, 0) for (l, n) in polar]
    rA = rank_mod(A, PR); rAb = rank_mod([A[i]+[bvec[i]] for i in range(len(A))], PR)
    status = 'no (rank)' if rAb == jm+1 else 'consistent mod p'
    line = "m=%2d P(m)=%3d j(m)=%3d rank_p(A)=%3d rank_p(A|b)=%3d  %s" % (m, len(polar), jm, rA, rAb, status)
    if rAb == jm and rA == jm:
        x = solve_Q(A, bvec)
        if x is None: line += "  [no rational solution]"
        else:
            # coefficients c(0,l), c(1,l) of the solution
            phi = {}
            for xi, bas in zip(x, basis):
                if xi == 0: continue
                for n in (0, 1):
                    for l, c in bas.get(n, {}).items():
                        phi[(n, l)] = phi.get((n, l), 0)+xi*c
            c00 = phi.get((0, 0), 0)
            q1 = [phi.get((1, l), 0) for l in range(0, m+2)]
            while q1 and q1[-1] == 0: q1.pop()
            den = max(f.denominator for f in x)
            line += "  SOLUTION: c(0,0)=%s (12m-2=%d), q^1: %s, max denominator %d" % (c00, 12*m-2, [str(v) for v in q1], den)
    print(line, flush=True)
print("time %.1f s" % (time.time()-t0))
