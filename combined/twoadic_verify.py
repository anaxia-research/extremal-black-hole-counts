"""Conjecture g3:conj:2adic.
(1) Exact check of the identities used in the proof of part (b):
    h = x prod(1+x^n)^24, H(x) = h(x^2):
    h^2 - (48 H + 4096 H^2) h - H = 0,
    odd part of h  = h - 24 H - 2048 H^2,
    sqrt(H) = x prod(1+x^{2n})^12,  h = 24H + 2048H^2 + sqrt(H)(1+256H)sqrt(1+64H),
    (1+256H)^2 (1+64H) = 1 + 576H + 98304H^2 + 4194304H^3,
    the identity Q_odd = 4 x [Q(x^2)^2/Q(x)] (3 + 256H + 4 sqrt(H) S(H)), Q = prod(1+x^n)^12,
    all to order x^NID in exact integer arithmetic.
(2) Part (b): v2(b1(n-1)) >= a(n mod 8) for n < N (modulo 2^63).
(3) Part (a) for all k and all n < N via the sufficient condition
    12(r-1) + v2(b_r(n-r)) >= v2(b_1(n-1)) for 2 <= r <= R, with 12 R >= max v2(b_1(n-1)).
Usage: python3 twoadic_verify.py N NID"""
import flint, sys, time
N = int(sys.argv[1]); NID = int(sys.argv[2]); MOD = 2**63
t0 = time.time()
# ---- (1) exact identities with fmpz_poly
X = flint.fmpz_poly([0, 1])
def tr(p, n): return flint.fmpz_poly(p.coeffs()[:n])
def prod1px(n, step, e):   # prod_{j>=1} (1+x^{step j})^e mod x^n
    P = flint.fmpz_poly([1])
    for j in range(1, n):
        if step*j >= n: break
        P = tr(P*flint.fmpz_poly([1]+[0]*(step*j-1)+[1])**e, n)
    return P
L = NID
flint.ctx.cap = L + 10
B = prod1px(L, 1, 24); h = tr(X*B, L)
H = tr(X*X*prod1px(L, 2, 24), L)
assert tr(h*h - (48*H + 4096*H*H)*h - H, L) == 0
hodd = flint.fmpz_poly([c if i % 2 else 0 for i, c in enumerate(h.coeffs())])
assert hodd == tr(h - 24*H - 2048*H*H, L)
sH = tr(X*prod1px(L, 2, 12), L)
assert tr(sH*sH, L) == H
# sqrt(1+64H) as a power series in H with integer coefficients 2^(4j+1) C_{j-1} (-1)^(j-1)
from math import comb
def catalan(j): return comb(2*j, j)//(j+1)
S64 = flint.fmpz_poly([1]); Hp = flint.fmpz_poly([1])
for j in range(1, L):
    Hp = tr(Hp*H, L)
    if Hp == 0: break
    S64 += (-1)**(j-1) * 2**(4*j+1) * catalan(j-1) * Hp
assert tr(S64*S64, L) == tr(1 + 64*H, L)
assert tr(h, L) == tr(24*H + 2048*H*H + sH*tr((1+256*H)*S64, L), L)
assert (1+256*H)**2*(1+64*H) == 1 + 576*H + 98304*H**2 + 4194304*H**3
# S(H) defined by (1+256H) sqrt(1+64H) - 1 = 32 H S(H); check integrality of S and the Q_odd identity
A = tr((1+256*H)*S64, L) - 1
# divide by 32 H: coefficients of A as series in H; recompute S in H-variable directly
Sh = flint.fmpz_poly([0]); Hp = flint.fmpz_poly([1])
# (1+256H)(1 + sum_j s_j H^j) - 1 = sum_j (s_j + 256 s_{j-1}) H^j  with s_0 = 1
s = [1] + [(-1)**(j-1) * 2**(4*j+1) * catalan(j-1) for j in range(1, L//2+3)]
t = [s[j] + 256*s[j-1] for j in range(1, L//2+3)]           # coefficient of H^j, j>=1
assert all(c % 32 == 0 for c in t)
Scoef = [c//32 for c in t]                               # S(H) = sum_j Scoef[j-1] H^(j-1)
SH = flint.fmpz_poly([0]); Hp = flint.fmpz_poly([1])
for c in Scoef:
    SH += c*Hp; Hp = tr(Hp*H, L)
    if Hp == 0: break
Q = prod1px(L, 1, 12); Q2 = prod1px(L, 2, 12)
Qodd = flint.fmpz_poly([c if i % 2 else 0 for i, c in enumerate(Q.coeffs())])
Qinv = flint.fmpz_poly((1/flint.fmpz_series(Q, prec=L)).coeffs())  # integral since Q(0)=1
rhs = tr(4*X*tr(tr(Q2*Q2, L)*Qinv, L)*tr(3 + 256*H + 4*sH*SH, L), L)
assert tr(Qodd, L) == rhs
# F(q) = sum_j b(2j) q^j  is congruent to Q mod 32
Fq = flint.fmpz_poly([B.coeffs()[2*j] if 2*j < L else 0 for j in range((L+1)//2)])
assert all(((a - b) % 32) == 0 for a, b in zip(Fq.coeffs(), Q.coeffs()[:len(Fq.coeffs())]))
print("identities checked exactly to order x^%d (%.1f s)" % (L, time.time()-t0), flush=True)
# ---- (2), (3) modulo 2^63
def pent(N, step):
    c = [0]*N; k = 0
    while True:
        done = True
        for kk in ([0] if k == 0 else [k, -k]):
            e = step*(kk*(3*kk-1)//2)
            if e < N: c[e] = (c[e] + (1 if kk % 2 == 0 else -1)) % MOD; done = False
        if done and k > 0: break
        k += 1
    return flint.nmod_poly(c, MOD)
D = pent(N, 2).mul_low(pent(N, 1).inverse_series_trunc(N), N)
Bs = [None, D.pow_trunc(24, N)]
for r in range(2, 7): Bs.append(Bs[-1].mul_low(Bs[1], N))
bs = [None] + [[int(c) for c in p.coeffs()] + [0]*(N - p.length()) for p in Bs[1:]]
def v2(a):
    if a == 0: return 99
    return (a & -a).bit_length()-1
a = [9, 0, 3, 2, 6, 1, 5, 3]
vmax = 0; ok2 = True; ok1 = True; gaps = {r: 0 for r in range(2, 7)}; eq = set()
for n in range(1, N):
    v1 = v2(bs[1][n-1])
    if v1 >= 63: print("precision exceeded at n =", n); ok1 = False; continue
    vmax = max(vmax, v1)
    if v1 < a[n % 8]: ok2 = False
    if v1 == a[n % 8]: eq.add(n % 8)
    for r in range(2, 7):
        if n - r >= 0:
            vr = v2(bs[r][n-r])
            gaps[r] = max(gaps[r], v1 - min(vr, 63))
            if 12*(r-1) + min(vr, 63) < v1: ok1 = False
print("n < %d: part (b) lower bounds hold: %s; equality attained in classes %s" % (N, ok2, sorted(eq)))
print("max v2(b_1(n-1)) = %d (so r <= 6 suffices: 12*6 = 72 > %d)" % (vmax, vmax))
print("max gaps v2(b1(n-1)) - v2(b_r(n-r)) for r=2..6:", gaps, " (allowed 12(r-1))")
print("part (a) holds for all k >= 1 and all n < %d: %s" % (N, ok1 and vmax < 72))
print("time %.1f s" % (time.time()-t0))
