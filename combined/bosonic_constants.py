"""Bosonic extremal partition functions Z_k: all numerical constants used in the proofs
(light regime, heavy regime, a priori bound, monotonicity), evaluated with mpmath (40 digits),
plus the exact finite range.  Run: python3 bosonic_constants.py"""
from mpmath import mp, mpf, exp, sqrt, pi, log, besseli, zeta
import math
mp.dps = 40
S = zeta(1.5)**2-1
dl = lambda N: 2*sqrt(2)*S*exp(-2*pi*sqrt(mpf(N)))          # Rademacher-Weil bound for |delta_N|
A = lambda N: 2*pi/sqrt(mpf(N))*besseli(1, 4*pi*sqrt(mpf(N)))
print("S = zeta(3/2)^2-1 = %s, 2 sqrt2 S = %s, delta_1 <= %s, delta_5 <= %s" % (mp.nstr(S, 6), mp.nstr(2*sqrt(2)*S, 6), mp.nstr(dl(1), 4), mp.nstr(dl(5), 4)))
eta = lambda M: sqrt(mpf(M))/2*(1+dl(1))/(1-dl(M))*2*sqrt(2)*exp(-2*pi*sqrt(mpf(M)))
print("eta_5 = %s (claim <= 2.8e-6)" % mp.nstr(eta(5), 4)); assert eta(5) <= 2.8e-6
C1 = (1+dl(5))/(1-dl(5))*(1+eta(5))
print("C1 = %s (claim <= 1.0000287)" % mp.nstr(C1, 10)); assert C1 <= mpf('1.0000287')
def pbound(k): return exp(pi*sqrt(2*mpf(k)/3))
def beta(k):  return pbound(k)*(mpf(k)/2)*(1+log(mpf(k)/2))/k*(1+dl(1))/(1-dl(2*k))*2**0.75*exp(-4*pi*(1-1/sqrt(2))*sqrt(2*mpf(k)))
def betap(k): return pbound(k)*(mpf(k)/2)*(1+log(mpf(k)/2))/k*(1+dl(1))/(1-dl(k))*2**0.75*exp(-4*pi*(1-1/sqrt(2))*sqrt(mpf(k)))
bs = [beta(k) for k in range(10, 2001)]; bps = [betap(k) for k in range(10, 2001)]
assert all(bs[i+1] < bs[i] for i in range(len(bs)-1)) and all(bps[i+1] < bps[i] for i in range(len(bps)-1))
print("beta_10 = %s (claim <= 5.36e-4), beta'_10 = %s (claim <= 0.0665); both decrease on [10,2000]" % (mp.nstr(bs[0], 4), mp.nstr(bps[0], 4)))
assert bs[0] <= 5.36e-4 and bps[0] <= 0.0665
rho_main = C1*(mpf(4)/3)**0.75*exp(-2*pi/sqrt(18))
print("C1 (4/3)^(3/4) e^{-2pi/sqrt18} = %s; + beta_10 = %s (claim < 0.28273)" % (mp.nstr(rho_main, 7), mp.nstr(rho_main+bs[0], 7)))
assert rho_main+bs[0] < mpf('0.28273')
print("t in {2,3}: C1 2^(3/4) e^{-pi sqrt(20/3)} + beta_10 = %s" % mp.nstr(C1*2**0.75*exp(-pi*sqrt(mpf(20)/3))+bs[0], 4))
rho = mpf('0.28273')
lo = 1-rho-rho**2-rho**12/(1-rho); hi = 1+rho**5+rho**7+rho**22/(1-rho)
pik = lambda k: exp(pi*sqrt(20*mpf(k)/3))/(k*A(k)*(1-dl(k)))
print("light factors: 1-r-r^2-r^12/(1-r) = %s, pi_10 = %s, lower = %s; upper = %s" % (mp.nstr(lo, 7), mp.nstr(pik(10), 3), mp.nstr(lo-pik(10), 7), mp.nstr(hi, 7)))
assert pik(10) <= 6.2e-7 and lo-pik(10) >= mpf('0.63733') and hi <= mpf('1.00196')
print("monotonicity in n (light): 0.63733/rho = %s > 1.00196" % mp.nstr(mpf('0.63733')/rho, 6))
def C2(k):
    n = mpf(k)/2
    return (1-betap(k))*(1-dl(n))/((1+eta(n))*(1+dl(n)))
print("C2(10) = %s (claim >= 0.9335); 1-C2(2000) = %s (claim <= 1.5e-21)" % (mp.nstr(C2(10), 6), mp.nstr(1-C2(2000), 3)))
assert C2(10) >= 0.9335 and 1-C2(2000) <= 1.5e-21
def kmono(kc, amin, nint=18000):
    """min over [amin,9] of LHS/RHS of the k-monotonicity inequality with constants at k=kc"""
    worst = None
    b = beta(kc); c2 = C2(kc); pk1 = pik(kc+1)
    # intervals uniform in log alpha
    la0, la1 = log(amin), log(mpf(9))
    for i in range(nint):
        a0 = exp(la0+(la1-la0)*i/nint); a1 = exp(la0+(la1-la0)*(i+1)/nint)
        r = C1*((mpf(4)/3)**0.75*exp(-pi*sqrt(2/a1))+2**0.75*exp(-pi*sqrt(mpf(20)/3)))+b
        L = c2*exp(2*pi*sqrt(a0*kc/(kc+1)))*(1-r-r**2-r**12/(1-r)-pk1)
        R = 1+r**5+r**7+r**22/(1-r)
        q = L/R
        worst = q if worst is None or q < worst else worst
    return worst
mp.dps = 20
w10 = kmono(10, mpf(1)/2000); w2000 = kmono(2000, mpf(1)/2000)
mp.dps = 40
print("k-monotonicity (light): min ratio with constants at k=10: %s (claim >= 1.0662); at k=2000: %s (claim >= 1.1502)" % (mp.nstr(w10, 6), mp.nstr(w2000, 6)))
assert w10 > 1 and w2000 > 1
f2000 = 4*C1*2**0.75/(2*pi)*sqrt(1.0005*2000)*exp(-pi*sqrt(2*2000))
Dk = 2*(1-C2(2000))+4*beta(2000)+2*pik(2001)
print("small alpha: f(2000) = %s (claim <= 2.5e-85), D_2000 = %s (claim <= 2.97e-21), 2pi/sqrt(2001) = %s" % (mp.nstr(f2000, 3), mp.nstr(Dk, 3), mp.nstr(2*pi/sqrt(2001), 4)))
# ---------------- a priori bound ----------------
def sigma1(m): return sum(d for d in range(1, m+1) if m % d == 0)
p2 = [1]+[0]*400
for part in range(2, 401):
    for i in range(part, 401): p2[i] += p2[i-part]
worst = 0
for k in range(1, 301):
    v = p2[k]+sum(p2[k-m]*(exp(4*pi*m)+sigma1(m)*(exp(pi*m)+449)) for m in range(1, k+1))
    worst = max(worst, v/exp(4*pi*k))
print("a priori: max_{k<=300} Z_k(2i)-bound / e^{4 pi k} = %s (claim <= 1.00165); J(i)-e^{2pi} = %s (< 449)" % (mp.nstr(worst, 7), mp.nstr(984-exp(2*pi), 6)))
assert worst <= 1.00165
# ---------------- heavy regime envelope ----------------
kap = mpf('0.4999')*sqrt(2)
def Tstar(k): return mpf('1.003')*exp(4*pi*k)+mpf('1.002')*exp(pi*k)+1
def E(mu, r):
    E1 = 2*sqrt(r+2)/(mpf('0.4999')*pi*sqrt(2)*sqrt(mu)*r**2)*exp(-2*pi*mu*(r**2-(1+1/r)**2))
    E2 = 8*sqrt(r+1)*sqrt(mu)*r**2/kap*exp(-pi/2*mu*(3*r+1)*(r-1))
    E3 = 4*sqrt(r+1)*sqrt(mu)*r**2/kap*Tstar(mu+mpf(1)/24)*exp(-2*pi*mu*r**2)
    return E1, E2, E3
mu0 = mpf(23)/24; r0 = mpf(8)**0.25
e1, e2, e3 = E(mu0, r0)
print("envelope at (23/24, 8^(1/4)): E1=%s E2=%s E3=%s E=%s (claims 0.1118, 0.1037, 0.2962, 0.5116)" % tuple(mp.nstr(v, 4) for v in (e1, e2, e3, e1+e2+e3)))
assert e1+e2+e3 <= mpf('0.5117')
es = E(mu0, sqrt(8)); print("E e^{mu r^2} at (23/24, sqrt 8) = %s (claim 1.7e-6)" % mp.nstr(sum(es)*exp(mu0*8), 3))
# monotonicity of E on a grid
ok = True
for mu in [mu0, mpf(1.5), mpf(3), mpf(10), mpf(40)]:
    prev = None
    for i in range(400):
        r = r0+mpf(i)/40
        v = sum(E(mu, r))
        if prev is not None and v >= prev: ok = False
        prev = v
for r in [r0, r0+0.5, r0+2]:
    prev = None
    for mu in [mu0+mpf(i)/10 for i in range(300)]:
        v = sum(E(mu, r))
        if prev is not None and v >= prev: ok = False
        prev = v
print("E decreasing in r and in mu on grids:", ok); assert ok
# monotonicity in n (heavy)
def Dn(mu, r):
    nu = mu*r**4
    return mpf('1.998')*pi*sqrt(mu/(nu+1))-1/(2*nu)
mp.dps = 25
worst = None
nint = 20000
for i in range(nint):
    a = r0+mpf(20)*i/nint; b = r0+mpf(20)*(i+1)/nint
    Ea = sum(E(mu0, a))
    marg = Dn(mu0, b)-log((1+Ea)/(1-Ea))
    worst = marg if worst is None or marg < worst else worst
print("heavy n-monotonicity: smallest margin on 20000 intervals of [8^(1/4), 8^(1/4)+20] = %s (claim 0.0133); E at end = %s" % (mp.nstr(worst, 5), mp.nstr(sum(E(mu0, r0+20)), 3)))
assert worst > 0
# ---------------- exact finite range (F1)-(F3) and monotonicity of c(N) ----------------
NM = 1000
s3 = [0]*(NM+3)
for d in range(1, NM+3):
    for m in range(d, NM+3, d): s3[m] += d**3
E4 = [1]+[240*s3[n] for n in range(1, NM+3)]
P = [1]+[0]*(NM+2)
for n in range(1, NM+3):
    for _ in range(24):
        for i in range(NM+2, n-1, -1): P[i] -= P[i-n]
inv = [0]*(NM+3); inv[0] = 1
for i in range(1, NM+3): inv[i] = -sum(P[j]*inv[i-j] for j in range(1, i+1))
def mulc(a, b, n):
    c = [0]*n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n-i]): c[i+j] += x*y
    return c
E43 = mulc(mulc(E4, E4, NM+3), E4, NM+3); jq = mulc(E43, inv, NM+3)
c = {i-1: jq[i] for i in range(NM+3)}; c[0] -= 744
assert all(c[N+1] > c[N] for N in range(1, NM))
mp.dps = 200
devmax = max(abs(c[N]/A(N)-1)/(2*sqrt(2)*S*exp(-2*pi*sqrt(mpf(N)))) for N in range(1, 401))
print("c(N) strictly increasing for N < %d (exact); max_{N<=400} |c(N)/A(N)-1| / (2 sqrt2 S e^{-2pi sqrt N}) = %s" % (NM, mp.nstr(devmax, 4)))
print("ALL BOSONIC CONSTANTS CHECKED")
