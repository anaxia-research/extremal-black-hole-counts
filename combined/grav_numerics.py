"""Numerical data, conjecture checks and figures for the paper on extremal three-dimensional gravity.
Run: python3 grav_numerics.py   (a few minutes)"""
import math, os, time
from mpmath import mp, mpf, sqrt, cosh, pi, log10, exp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'axes.linewidth': 0.6, 'lines.linewidth': 1.1,
                     'grid.color': '0.85', 'grid.linewidth': 0.5, 'legend.frameon': False, 'mathtext.fontset': 'cm'})
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figs')
os.makedirs(OUT, exist_ok=True)
t0 = time.time()
mp.dps = 450
def mul(a, b, n):
    c = [0]*n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n-i]):
                if y: c[i+j] += x*y
    return c
def euler(L):
    e = [0]*(L+1); k = 0
    while True:
        done = True
        for kk in ([k, -k] if k else [0]):
            j = kk*(3*kk-1)//2
            if j <= L: e[j] += (-1)**abs(kk); done = False
        if done and k > 0: break
        k += 1
    return e
# ---------- J coefficients ----------
LJ = 4002
s3 = [0]*(LJ+3)
for d in range(1, LJ+3):
    for m in range(d, LJ+3, d): s3[m] += d**3
E4 = [1]+[240*s3[n] for n in range(1, LJ+3)]
eu = euler(LJ+2); e3 = mul(mul(eu, eu, LJ+3), eu, LJ+3); e6 = mul(e3, e3, LJ+3); e12 = mul(e6, e6, LJ+3); P24 = mul(e12, e12, LJ+3)
inv = [0]*(LJ+3); inv[0] = 1
for i in range(1, LJ+3): inv[i] = -sum(P24[j]*inv[i-j] for j in range(1, i+1))
jq = mul(mul(mul(E4, E4, LJ+3), E4, LJ+3), inv, LJ+3)
cJ = {i-1: jq[i] for i in range(LJ+3)}; cJ[0] -= 744
print("J coefficients done %.0fs" % (time.time()-t0))
# ---------- bosonic p_k(n), k<=20, n<=200 ----------
p2 = [1]+[0]*5000
for part in range(2, 5001):
    for i in range(part, 5001): p2[i] += p2[i-part]
def wB(k, n):
    if n <= 0: return p2[k+n]
    return sum(p2[k-m]*(m//a)*cJ[m*n//(a*a)] for m in range(1, k+1) for a in range(1, m+1) if m % a == 0 and n % a == 0)
EP = {}
k = 0
while True:
    done = True
    for kk in ([k, -k] if k else [0]):
        j = kk*(3*kk-1)//2
        if j <= 200: EP[j] = (-1)**abs(kk); done = False
    if done and k > 0: break
    k += 1
pk = {}
for k in range(1, 21):
    u = [0]+[wB(k, t)-p2[k+t] for t in range(1, 201)]
    pk[k] = [None]+[sum(s*u[n-j] for j, s in EP.items() if j < n) for n in range(1, 201)]
def M0(k, n):
    nu = mpf(n)+mpf(1)/24; mu = mpf(k)-mpf(1)/24; mup = mpf(k)-mpf(25)/24
    v = sqrt(2/nu)*cosh(4*pi*sqrt(mu*nu))
    if k >= 2: v -= sqrt(2/nu)*cosh(4*pi*sqrt(mup*nu))
    return v
print("bosonic relative errors p_k(n)/M0-1:")
for k in (1, 2, 3, 5, 10):
    print("  k=%d:" % k, [mp.nstr(pk[k][n]/M0(k, n)-1, 2) for n in (1, 2, 5, 10, 50, 100)])
Cmax = max(abs(pk[k][n]/M0(k, n)-1)/exp(-2*pi*sqrt((mpf(k)-mpf(1)/24)*(mpf(n)+mpf(1)/24))) for k in range(1, 21) for n in range(1, 201))
print("  max over k<=20, n<=200 of |p_k(n)/M0-1| e^{2 pi sqrt(mu nu)} = %s" % mp.nstr(Cmax, 4))
lcB = all(pk[k][n]**2 > pk[k][n-1]*pk[k][n+1] for k in pk for n in range(2, 200))
print("  bosonic log-concavity for k<=20, 2<=n<=199:", lcB)
fig, ax = plt.subplots(figsize=(5.2, 3.2))
for k, st in [(1, '-'), (2, '--'), (5, '-.'), (10, ':')]:
    ns = list(range(1, 201))
    ax.plot([math.sqrt(n) for n in ns], [float(log10(pk[k][n])) for n in ns], 'k'+st, label=r'$k=%d$' % k)
ax.set_xlabel(r'$\sqrt{n}$'); ax.set_ylabel(r'$\log_{10}p_k(n)$'); ax.grid(True); ax.legend(loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'bosonic_counts.pdf')); plt.close(fig)
# ---------- N=1: kappa, d, N_k(j) ----------
KN = 3100
A = [0]*(KN+2); A[0] = 1
for n in range(1, KN+2):
    e = 2*n-1
    if e > KN+1: break
    for _ in range(24):
        for i in range(KN+1, e-1, -1): A[i] += A[i-e]
kappa = [0]+[A[N+1] for N in range(1, KN+1)]
LD = 3100
dd = [1]+[0]*LD
for n in range(1, LD+1):
    e = 2*n+1
    if e <= LD:
        for i in range(LD, e-1, -1): dd[i] += dd[i-e]
    e = 2*n+2
    if e <= LD:
        for i in range(e, LD+1): dd[i] += dd[i-e]
def eps_a(a, N):
    if a % 2 == 1: return kappa[N]
    if a % 4 == 2: return (-1)**(N+1)*kappa[N]
    return cJ[N]
def kappa_m(m, n): return sum((m//a)*eps_a(a, m*n//(a*a)) for a in range(1, m+1) if m % a == 0 and n % a == 0)
def wN(k, j): return dd[k+j] if j <= 0 else sum(dd[k-m]*kappa_m(m, j) for m in range(1, k+1))
TRI = []
i = 0
while i*(i+1)//2 <= 200: TRI.append((i*(i+1)//2, -1 if i % 4 in (1, 2) else 1)); i += 1
Nk = {}
for k in range(1, 13):
    u = [0]+[wN(k, t)-dd[k+t] for t in range(1, 201)]
    Nk[k] = [None]+[sum(s*u[j-t] for t, s in TRI if t < j) for j in range(1, 201)]
def MN(k, j):
    nu = mpf(j)+mpf(1)/8; mu = mpf(k)-mpf(1)/8; mup = mpf(k)-mpf(9)/8
    v = cosh(2*pi*sqrt(mu*nu))/sqrt(nu)
    if k >= 2: v -= cosh(2*pi*sqrt(mup*nu))/sqrt(nu)
    return v
print("N=1 relative errors N_k(j)/M_k(j)-1:")
for k in (1, 2, 3, 5, 10):
    print("  k=%d:" % k, [mp.nstr(Nk[k][j]/MN(k, j)-1, 2) for j in (1, 2, 5, 10, 50, 100)])
CmaxN = max(abs(Nk[k][j]/MN(k, j)-1)/exp(-pi*sqrt((mpf(k)-mpf(1)/8)*(mpf(j)+mpf(1)/8))) for k in range(1, 13) for j in range(1, 201))
print("  max over k<=12, j<=200 of |N_k(j)/M_k(j)-1| e^{pi sqrt(mu nu)} = %s" % mp.nstr(CmaxN, 4))
print("  N=1 log-concavity for k<=12, 2<=j<=199:", all(Nk[k][j]**2 > Nk[k][j-1]*Nk[k][j+1] for k in Nk for j in range(2, 200)))
# Ramond index
Lam = [0]*(KN+1); Lam[0] = 1
for n in range(1, KN+1):
    mo = 2*n-1
    if mo > KN: break
    r = 1
    while r*mo <= KN:
        Lam[r*mo] -= 24*mo*(-1)**(r-1); r += 1
beta = [(-1)**k*sum(dd[i]*Lam[k-i] for i in range(k+1)) for k in range(3001)]
fig, ax = plt.subplots(figsize=(5.2, 3.0))
ks = list(range(1, 61))
ax.plot([k for k in ks if beta[k] > 0], [math.log10(abs(beta[k])) for k in ks if beta[k] > 0], 'ko', ms=3, label=r'$\beta_k>0$')
ax.plot([k for k in ks if beta[k] < 0], [math.log10(abs(beta[k])) for k in ks if beta[k] < 0], 'o', mfc='white', mec='k', ms=3, label=r'$\beta_k<0$')
kk = [k/10 for k in range(80, 601)]
ax.plot(kk, [math.log10(math.pi/(2*math.sqrt(k))*math.exp(math.pi*math.sqrt(k/2))) for k in kk], color='0.5', lw=0.9, label='asymptotic law')
ax.set_xlabel(r'$k$'); ax.set_ylabel(r'$\log_{10}|\beta_k|$'); ax.grid(True); ax.legend(loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'ramond_index.pdf')); plt.close(fig)
# ---------- Ramond primaries via the exact formula ----------
def series_E(r, L):
    so = [0]*(L+1)
    for d in range(1, L+1, 2):
        for m in range(d, L+1, d): so[m] += d
    Ls = [1]+[24*so[i] for i in range(1, L+1)]
    Ls = mul(Ls, [1, 1]+[0]*(L-1), L+1)
    c = [1]+[0]*L
    for n in range(1, L+1):
        e = 2*n-1
        if e <= L:
            for _ in range(24*r-1):
                for i in range(e, L+1): c[i] += c[i-e]
        e = 2*n
        if e <= L:
            for i in range(e, L+1): c[i] += c[i-e]
    return mul(Ls, c, L+1)
def series_rho(r, L):
    c = [1]+[0]*L
    for n in range(1, L+1):
        for _ in range(24*r-3):
            for i in range(L, n-1, -1): c[i] += c[i-n]
    T = [0]*(L+1); i = 0
    while i*(i+1)//2 <= L: T[i*(i+1)//2] = 1; i += 1
    return mul(c, T, L+1)
KR, NR = 20, 100
eser = {r: series_E(r, KR) for r in range(1, KR+1)}
rser = {r: series_rho(r, NR) for r in range(1, KR+1)}
def Rk(k, n):
    m = math.isqrt(n); v = 0
    if m*m == n: v += (-1)**m*beta[k]
    v2 = sum(4096**r*rser[r][n-r]*eser[r][k-r] for r in range(1, min(k, n)+1))
    assert v2 % 2 == 0
    return v+v2//2
def MR(k, n):
    mu = mpf(k)-mpf(1)/8; mup = mpf(k)-mpf(9)/8
    v = cosh(2*pi*sqrt(2*mu*n))
    if k >= 2: v += cosh(2*pi*sqrt(2*mup*n))
    return v/sqrt(mpf(n))
RK = {k: [None]+[Rk(k, n) for n in range(1, NR+1)] for k in range(1, KR+1)}
print("Ramond relative errors R_k(n)/M^R_k(n)-1:")
for k in (1, 2, 5, 10, 20):
    print("  k=%d:" % k, [mp.nstr(RK[k][n]/MR(k, n)-1, 2) for n in (1, 2, 5, 10, 50, 100)])
CmaxR = max(abs(RK[k][n]/MR(k, n)-1)*exp(mpf(4)/3*pi*sqrt(2*(mpf(k)-mpf(1)/8)*n)) for k in RK for n in range(1, NR+1))
print("  max over k<=20, n<=100 of |R_k(n)/M^R-1| e^{(4/3) pi sqrt(2 mu n)} = %s" % mp.nstr(CmaxR, 4))
print("  Ramond log-concavity in n and in k:", all(RK[k][n]**2 > RK[k][n-1]*RK[k][n+1] for k in RK for n in range(2, NR)),
      all(RK[k][n]**2 > RK[k-1][n]*RK[k+1][n] for k in range(2, KR) for n in range(1, NR+1)))
# N_k(1) < R_k(1) for k <= 3000
e1 = series_E(1, 3000)
NK1 = lambda k: sum(m*dd[k-m]*kappa[m] for m in range(1, k+1))-dd[k+1]
ok = True; minratio = None
for k in range(1, 3001):
    n1 = NK1(k); r1 = 2048*e1[k-1]-beta[k]
    if not n1 < r1: ok = False
    q = mpf(r1)/n1; minratio = q if minratio is None or q < minratio else minratio
print("N_k(1) < R_k(1) for all k <= 3000:", ok, " min ratio R_k(1)/N_k(1) =", mp.nstr(minratio, 6), "(2024/276 =", mp.nstr(mpf(2024)/276, 6), ")")
# windings figure
def wind(k, n): return [float(log10(mpf(4096)**r*rser[r][n-r]*eser[r][k-r]/2)) for r in range(1, min(k, n)+1)]
fig, ax = plt.subplots(figsize=(5.2, 3.1))
ax.plot(range(1, 21), wind(20, 20), 'ko-', ms=3, label=r'$k=n=20$')
ax.plot(range(1, 6), wind(20, 5), 'ks--', ms=3, mfc='white', label=r'$k=20$, $n=5$')
ax.plot(range(1, 6), wind(5, 20), 'k^:', ms=3, label=r'$k=5$, $n=20$')
ax.set_xticks(range(0, 21, 4)); ax.set_xlabel(r'winding $r$'); ax.set_ylabel(r'$\log_{10}\,\frac{1}{2}4096^r\rho_r(n-r)e_r(k-r)$'); ax.grid(True); ax.legend(loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'windings.pdf')); plt.close(fig)
print("winding maximum for k=n=20 at r =", 1+max(range(20), key=lambda i: wind(20, 20)[i]))
# window figure
ks = list(range(1, 61))
fig, ax = plt.subplots(figsize=(5.2, 3.1))
ax.plot(ks, [math.log10(2048*e1[k-1]-beta[k]) for k in ks], 'ko-', ms=2.5, label=r'$R_k(1)$, Ramond bound')
ax.plot(ks, [math.log10(NK1(k)) for k in ks], 'o-', color='k', mfc='white', ms=2.5, label=r'$N_k(1)$, NS bound')
ev = [k for k in ks if k >= 8 and k % 2 == 0]
ax.plot(ev, [math.log10(-beta[k]) for k in ev], 'k^-', ms=3, label=r'$-\beta_k$, even $k\geq 8$')
ax.set_xlabel(r'$k$'); ax.set_ylabel(r'$\log_{10}$'); ax.grid(True); ax.legend(loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'window.pdf')); plt.close(fig)
# ---------- N=2 figures ----------
def C(N):
    cnt = 0; u = 1
    while u*u <= N:
        cnt += 2*(2*math.isqrt((N-u*u)//4)+1); u += 2
    return cnt
def rho2(N):
    rr = 0; u = 1
    while u*u <= N:
        rem = N-u*u
        if rem % 4 == 0:
            b = math.isqrt(rem//4)
            if b*b == rem//4: rr += 2 if b == 0 else 4
        u += 2
    return rr
ms = list(range(1, 801, 2))
vals = [(2*C(2*m-1)-rho2(2*m-1))/m for m in ms]
fig, ax = plt.subplots(figsize=(5.2, 3.0))
ax.plot(ms, vals, 'o', color='0.4', ms=1.6, mec='none', label=r'$(2C(2m-1)-\rho(2m-1))/m$')
xx = [x/10 for x in range(10, 8001)]
ax.plot(xx, [3-1/x for x in xx], 'k-', label=r'$(3m-1)/m$')
ax.axhline(math.pi, color='k', ls='--', lw=1.2, label=r'$\pi$')
ax.set_xlim(0, 800); ax.set_ylim(1.9, 3.35); ax.set_xlabel(r'$m$ (odd)'); ax.grid(True); ax.legend(loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'odd_constraint.pdf')); plt.close(fig)
print("time %.0f s" % (time.time()-t0))
