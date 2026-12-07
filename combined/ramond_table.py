"""Ramond primaries R_k(n) for k <= 40, n <= 160 from the exact winding formula (Theorem F(i)), checked against a
direct evaluation of H_k = (-1)^k f_k(g_R) for k <= 14, n <= 25;
accuracy of the Cardy main term against the proven envelope E^+ of Theorem G, the uniform Cardy
constant, log-concavity, and the 2-adic pattern of the coefficients h_n of the Ramond partition function.
Run: python3 ramond_table.py"""
import math, time
from flint import fmpz_series, fmpz, ctx
from mpmath import mp, mpf, exp, sqrt, pi, cosh, log10
t0 = time.time()
KR, NR = 40, 160
mp.dps = 700
ctx.cap = NR+2
x = fmpz_series([0, 1])
P = fmpz_series([1])
for n in range(1, NR+2):
    P = P*(1+fmpz_series([0]*n+[1]))
T = fmpz_series([1 if (8*m+1) == math.isqrt(8*m+1)**2 else 0 for m in range(NR+2)])   # sum x^{i(i+1)/2}
rho = {r: P**(24*r-3)*T for r in range(1, KR+1)}
Bp = {r: P**(24*r) for r in range(1, KR+1)}
coef = lambda s, i: int(s.coeffs()[i]) if i < len(s.coeffs()) else 0
# E_r(p) up to p^KR
ctx.cap = KR+2
so = [0]*(KR+2)
for d in range(1, KR+2, 2):
    for m in range(d, KR+2, d): so[m] += d
Lm = fmpz_series([1]+[24*so[i] for i in range(1, KR+2)])
Qodd = fmpz_series([1]); Qev = fmpz_series([1])
for n in range(1, KR+2):
    Qodd = Qodd*(1-fmpz_series([0]*(2*n-1)+[1]))
    Qev = Qev*(1-fmpz_series([0]*(2*n)+[1]))
E = {r: (1+fmpz_series([0, 1]))*Lm/(Qodd**(24*r-1)*Qev) for r in range(1, KR+1)}
# Ramond index beta_k: sum beta_k p^k = D(-p) Lambda(-p), D(-p) = (1+p) prod (1-p^{2n-1})/(1-p^{2n})
Bt = (1+fmpz_series([0, 1]))*Lm*Qodd/Qev
beta = [coef(Bt, k) for k in range(KR+1)]
assert beta[1:11] == [24, 24, 95, 1, 143, 1, 262, -213, 453, -261], beta[1:11]
def R(k, n):
    m = math.isqrt(n); v = (-1)**m*beta[k] if m*m == n else 0
    s = sum(4096**r*coef(rho[r], n-r)*coef(E[r], k-r) for r in range(1, min(k, n)+1))
    assert s % 2 == 0
    return v+s//2
def h(k, n):
    return sum(4096**r*coef(Bp[r], n-r)*coef(E[r], k-r) for r in range(1, min(k, n)+1))
RK = {k: [None]+[R(k, n) for n in range(1, NR+1)] for k in range(1, KR+1)}
HK = {k: [None]+[h(k, n) for n in range(1, NR+1)] for k in range(1, KR+1)}
print("exact values computed, %.0f s" % (time.time()-t0))
assert RK[1][1:5] == [2024, 45056, 516096, 4145176]
def MR(k, n):
    mu = mpf(k)-mpf(1)/8; mup = mpf(k)-mpf(9)/8
    v = cosh(2*pi*sqrt(2*mu*n))
    if k >= 2: v += cosh(2*pi*sqrt(2*mup*n))
    return v/sqrt(mpf(n))
Ys = mpf('1.002'); c0 = 2*sqrt(2)-mpf(2)/9
def Ep(mu, r):
    E1 = 2*sqrt(2)/pi*sqrt(3*r+2)/(sqrt(mu)*r**2)*exp(pi*mu*((1+1/(3*r))**2-c0*r**2))
    E2 = 4*sqrt(2)*sqrt(3*r+1)*sqrt(mu)*r**2*exp(pi*mu*((3*r+1)**2/9-c0*r**2))
    E3 = 536*sqrt(3*r+1)*sqrt(mu)*r**2*exp(2*pi*Ys*(mu+mpf(1)/8)-c0*pi*mu*r**2)
    return E1+E2+E3
print("Table: k, n, R_k(n)/M^R_k(n)-1, E^+(mu,r)")
for (k, n) in [(1, 4), (1, 16), (2, 4), (2, 16), (5, 5), (5, 20), (10, 10), (10, 40), (20, 20), (40, 40), (40, 160)]:
    mu = mpf(k)-mpf(1)/8; r = (n/mu)**(mpf(1)/4)
    print("  %2d %3d  %s  %s" % (k, n, mp.nstr(RK[k][n]/MR(k, n)-1, 3), mp.nstr(Ep(mu, r), 3)))
best = (0, None)
for k in RK:
    for n in range(1, NR+1):
        v = abs(RK[k][n]/MR(k, n)-1)*exp(mpf(4)/3*pi*sqrt(2*(mpf(k)-mpf(1)/8)*n))
        if v > best[0]: best = (v, (k, n))
print("max over k<=40, n<=160 of |R_k(n)/M^R-1| e^{(4/3) pi sqrt(2 mu n)} = %s at (k,n) = %s" % (mp.nstr(best[0], 4), best[1]))
lcn = all(RK[k][n]**2 > RK[k][n-1]*RK[k][n+1] and HK[k][n]**2 > HK[k][n-1]*HK[k][n+1] for k in RK for n in range(2, NR))
lck = all(RK[k][n]**2 > RK[k-1][n]*RK[k+1][n] for k in range(2, KR) for n in range(1, NR+1))
print("log-concavity in n (R and h) and in k (R), k<=40, n<=160:", lcn, lck)
def v2(a):
    a = abs(a); c = 0
    while a % 2 == 0: a //= 2; c += 1
    return c
a = (9, 0, 3, 2, 6, 1, 5, 3)
ok1 = all(v2(HK[k][n]) >= v2(HK[1][n]) for k in HK for n in range(1, NR+1))
ok2 = all(v2(HK[1][n]) == 12+v2(coef(Bp[1], n-1)) for n in range(1, NR+1))
ok3 = all(v2(coef(Bp[1], n-1)) >= a[n % 8] for n in range(1, NR+1))
att = all(any(v2(coef(Bp[1], n-1)) == a[res] for n in range(1, NR+1) if n % 8 == res) for res in range(8))
print("2-adic: v2(h_n(k)) >= v2(h_n(1)):", ok1, "; v2(h_n(1)) = 12+v2(b_1(n-1)):", ok2, "; v2(b_1(n-1)) >= a(n mod 8):", ok3, "; equality attained in each class:", att)
assert lcn and lck and ok1 and ok2 and ok3 and att

# ---- independent check: H_k = (-1)^k f_k(g_R) computed directly, f_k = sum_m d(k-m) P_m with the
# ---- Faber polynomials P_m obtained by elimination from the q-expansion of the Hauptmodul g
KD, ND = 14, 25
LQ = KD+2
qg = [1]+[0]*LQ                       # q*g = prod (1+q^{2n-1})^24 - 24 q
for n in range(1, LQ+1):
    e = 2*n-1
    if e > LQ: break
    for _ in range(24):
        for i in range(LQ, e-1, -1): qg[i] += qg[i-e]
qg[1] -= 24
def lmul(a, b, L):
    c = [0]*(L+1)
    for i, u in enumerate(a[:L+1]):
        if u:
            for j, v in enumerate(b[:L+1-i]): c[i+j] += u*v
    return c
qgp = [[1]+[0]*LQ]                    # (q g)^j, index i <-> q^{i-j} in g^j
for j in range(1, KD+1): qgp.append(lmul(qgp[-1], qg, LQ))
Pm = [[1]]                            # P_m as coefficient lists in w
for m in range(1, KD+1):
    poly = [0]*m+[1]                  # w^m
    ser = qgp[m][:m+1]                # coefficients of q^{-m}..q^0 of g^m
    ser = {i-m: ser[i] for i in range(m+1)}
    for j in range(m-1, -1, -1):
        c = ser.get(-j, 0)
        if c:
            # subtract c * P_j(g), whose q^{-t} coefficients for 0<=t<=j are delta_{t,j}
            for d, u in enumerate(Pm[j]): poly[d] -= c*u
            ser[-j] -= c
    Pm.append(poly)
assert Pm[1] == [0, 1] and Pm[2][0] == -2*276
dds = [1]+[0]*KD                      # D(p) = prod (1+p^{2n+1})/(1-p^{2n+2})
for n in range(1, KD+1):
    e = 2*n+1
    if e <= KD:
        for i in range(KD, e-1, -1): dds[i] += dds[i-e]
    e = 2*n+2
    if e <= KD:
        for i in range(e, KD+1): dds[i] += dds[i-e]
Bx = [1]+[0]*ND
for n in range(1, ND+1):
    for _ in range(24):
        for i in range(ND, n-1, -1): Bx[i] += Bx[i-n]
W = [-24]+[-4096*Bx[i-1] for i in range(1, ND+1)]
Wp = [[1]+[0]*ND]
for j in range(1, KD+1): Wp.append(lmul(Wp[-1], W, ND))
okd = True
for k in range(1, KD+1):
    fk = [0]*(k+1)
    for m in range(0, k+1):
        for d, u in enumerate(Pm[m]): fk[d] += dds[k-m]*u
    Hk = [0]*(ND+1)
    for d, u in enumerate(fk):
        for i in range(ND+1): Hk[i] += u*Wp[d][i]
    Hk = [(-1)**k*v for v in Hk]
    if Hk[0] != beta[k]: okd = False
    for n in range(1, ND+1):
        if Hk[n] != HK[k][n]: okd = False
        twoR = sum((-1)**abs(m)*Hk[n-m*m] for m in range(-math.isqrt(n), math.isqrt(n)+1))
        if twoR != 2*RK[k][n]: okd = False
print("direct evaluation of H_k = (-1)^k f_k(g_R) for k<=14, n<=25 agrees with Theorem F(i) and with beta_k:", okd)
assert okd
print("time %.0f s" % (time.time()-t0))
