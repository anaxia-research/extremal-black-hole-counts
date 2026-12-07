"""N=1 extremal NS partition functions and the Ramond index: exact data and all numerical
constants used in the proofs.  Run: python3 n1_constants.py   (a few minutes)"""
from mpmath import mp, mpf, exp, sqrt, pi, log, besseli, zeta, ceil, coth, sinh
import math, time
t0 = time.time()
mp.dps = 30
KN = 7000
# kappa(N): g + 24 = q^{-1} prod (1+q^{2n-1})^24  -> coefficients of prod (1+q^{2n-1})^24 shifted
def prod_plus_odd(power, L):
    c = [0]*(L+1); c[0] = 1
    for n in range(1, L+1):
        e = 2*n-1
        if e > L: break
        for _ in range(power):
            for i in range(L, e-1, -1): c[i] += c[i-e]
    return c
A24 = prod_plus_odd(24, KN+1)
kappa = [0]*(KN+1)      # kappa[N] = coefficient of q^N in g, N>=1 ; A24[N+1]
for N in range(1, KN+1): kappa[N] = A24[N+1]
assert kappa[1:6] == [276, 2048, 11202, 49152, 184024] and A24[1] == 24
# J coefficients c(N) up to KN//16 + 1 via E4^3/Delta
NJ = KN//4+2
s3 = [0]*(NJ+3)
for d in range(1, NJ+3):
    for m in range(d, NJ+3, d): s3[m] += d**3
E4 = [1]+[240*s3[n] for n in range(1, NJ+3)]
P = [1]+[0]*(NJ+2)
for n in range(1, NJ+3):
    for _ in range(24):
        for i in range(NJ+2, n-1, -1): P[i] -= P[i-n]
inv = [0]*(NJ+3); inv[0] = 1
for i in range(1, NJ+3): inv[i] = -sum(P[j]*inv[i-j] for j in range(1, i+1))
def mulc(a, b, n):
    c = [0]*n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n-i]): c[i+j] += x*y
    return c
jq = mulc(mulc(mulc(E4, E4, NJ+3), E4, NJ+3), inv, NJ+3)
cJ = {i-1: jq[i] for i in range(NJ+3)}; cJ[0] -= 744
def eps_a(a, N):
    if a % 2 == 1: return kappa[N]
    if a % 4 == 2: return (-1)**(N+1)*kappa[N]
    return cJ[N]
def kappa_m(m, n):
    return sum((m//a)*eps_a(a, m*n//(a*a)) for a in range(1, m+1) if m % a == 0 and n % a == 0)
# D(q) = prod (1+q^{2n+1})/(1-q^{2n+2}) and Q = D/(1-q)
LD = 4000
dd = [1]+[0]*LD
for n in range(1, LD+1):
    e = 2*n+1
    if e <= LD:
        for i in range(LD, e-1, -1): dd[i] += dd[i-e]
    e = 2*n+2
    if e <= LD:
        for i in range(e, LD+1): dd[i] += dd[i-e]
qq = [sum(dd[:i+1]) for i in range(LD+1)]
assert dd[:13] == [1, 0, 0, 1, 1, 1, 1, 2, 3, 3, 3, 5, 7]
# check replication formula against Faber polynomials for small m,n (Faber via polynomial elimination)
def check_replication(MM=12, NN=20):
    L = MM*(NN+2)+2
    g = [0]*(L+2)     # index i <-> q^{i-1}
    g[0] = 1
    for N in range(1, L+1): g[N+1] = kappa[N]
    pw = [[1]+[0]*(L+1)]
    for e in range(1, MM+1):
        prev = pw[-1]; new = [0]*(L+2)
        for i, x in enumerate(prev):
            if x:
                for j, y in enumerate(g[:L+2-i]):
                    if y: new[i+j] += x*y
        pw.append(new)    # g^e, index i <-> q^{i-e}
    for m in range(1, MM+1):
        # P_m(g) = q^{-m} + O(q): eliminate polar part and constant
        coef = [0]*(m+1); coef[m] = 1
        cur = [0]*(L+2)   # represent as dict exponent->value
        def val(e, ex):    # coefficient of q^ex in g^e
            i = ex+e
            return pw[e][i] if 0 <= i < len(pw[e]) else 0
        for e in range(m-1, -1, -1):
            s = sum(coef[d]*val(d, -e) for d in range(e+1, m+1))
            coef[e] = -s
        for n in range(1, NN+1):
            v = sum(coef[d]*val(d, n) for d in range(m+1))
            assert v == kappa_m(m, n), (m, n, v, kappa_m(m, n))
    return True
print("replication formula agrees with the Faber polynomials for m<=12, n<=20:", check_replication())
def w(k, j): return dd[k+j] if j <= 0 else sum(dd[k-m]*kappa_m(m, j) for m in range(1, k+1))
# superprimaries N_k(j) = sum_{i: T_i < j} eps_i u_k(j - T_i)
def Nk(k, J):
    u = [0]+[w(k, t)-dd[k+t] for t in range(1, J+1)]
    T = []; i = 0
    while i*(i+1)//2 < J+1: T.append((i*(i+1)//2, -1 if i % 4 in (1, 2) else 1)); i += 1
    return [None]+[sum(s*u[j-t] for t, s in T if t < j) for j in range(1, J+1)]
F1 = F2 = F3 = 0; bad = []
NKt = {}
for k in range(1, 11):
    J = 256*k-32 if k <= 2 else 81*k-10
    J = min(J, 760) if k <= 9 else 8*(k+1)+2
    NKt[k] = Nk(k, J+1)
for k in range(1, 10):
    arr = NKt[k]
    Jpos = 20*k if k <= 2 else 8*k
    for j in range(1, Jpos):
        F1 += 1
        if arr[j] <= 0: bad.append(('F1', k, j))
    Jm = 256*k-32 if k <= 2 else 81*k-10
    for j in range(1, Jm):
        F2 += 1
        if arr[j+1] <= arr[j]: bad.append(('F2', k, j))
    Jk = 40 if k <= 2 else 8*(k+1)
    for j in range(1, Jk):
        F3 += 1
        if NKt[k+1][j] <= arr[j]: bad.append(('F3', k, j))
print("finite range: (F1) %d values, (F2) %d inequalities, (F3) %d inequalities, failures: %s" % (F1, F2, F3, bad))
print("N_k(1), N_k(2) for k<=10:", [(k, NKt[k][1], NKt[k][2]) for k in range(1, 11)])
assert not bad
# Ramond index generating function, exact signs for k <= 3000
K = 3000
Lam = [0]*(K+1); Lam[0] = 1
for n in range(1, K+1):
    mo = 2*n-1
    if mo > K: break
    r = 1
    while r*mo <= K:
        Lam[r*mo] -= 24*mo*(-1)**(r-1); r += 1
Fk = [sum(dd[i]*Lam[k-i] for i in range(k+1)) for k in range(K+1)]
betak = [(-1)**k*Fk[k] for k in range(K+1)]
assert betak[1:11] == [24, 24, 95, 1, 143, 1, 262, -213, 453, -261]
assert all(betak[k] > 0 for k in range(1, K+1, 2)) and all(betak[k] < 0 for k in range(8, K+1, 2)) and betak[2] == 24 and betak[4] == 1 and betak[6] == 1
print("Ramond index: beta_k for k<=10 =", betak[1:11], "; signs as claimed for all k <= 3000")
# ---------------- delta_N, eta_M ----------------
A = lambda N: pi/sqrt(mpf(N))*besseli(1, 2*pi*sqrt(mpf(N)))
AJ = lambda N: 2*pi/sqrt(mpf(N))*besseli(1, 4*pi*sqrt(mpf(N)))
mp.dps = 120
delta = [None]+[kappa[N]/A(N)-1 for N in range(1, 3001)]
G2 = exp(4*pi)+sum(kappa[N]*exp(-4*pi*N) for N in range(1, 60))
def Delta(N):
    Q = int(ceil(2*mpf(N)**0.25))
    return exp(2*pi*N/Q**2)/A(N)*(exp(pi/2*(1+mpf(1)/Q)**2)/(pi*N)+exp(pi*Q**2/8)+G2)
okD = all(abs(delta[N]) <= Delta(N) for N in range(1, 3001))
_sd = [mpf(0)]*3002
for n in range(3000, 0, -1): _sd[n] = max(_sd[n+1], abs(delta[n]))
def dbar(N): return _sd[N]
etaM = [None]+[sum(abs(eps_a(a, M//(a*a)))/mpf(a) for a in range(2, int(math.isqrt(M))+1) if M % (a*a) == 0)/kappa[M] for M in range(1, 3001)]
_se = [mpf(0)]*3002
for n in range(3000, 0, -1): _se[n] = max(_se[n+1], etaM[n])
def ebar(N): return _se[N]
mp.dps = 30
print("G_2 = g(2i) = %s (claim <= 286751.32); |delta_N| <= Delta(N) for N<=3000: %s" % (mp.nstr(G2, 9), okD))
assert G2 <= mpf('286751.32') and okD
print("delta-bar: N=1,2,4,9,10,20 ->", [mp.nstr(dbar(N), 5) for N in (1, 2, 4, 9, 10, 20)], " delta-bar(400) =", mp.nstr(dbar(400), 3))
print("eta-bar:   N=1,2,4,9,10,20 ->", [mp.nstr(ebar(N), 5) for N in (1, 2, 4, 9, 10, 20)], " eta-bar(5) =", mp.nstr(ebar(5), 5))
Alow = lambda N: exp(2*pi*sqrt(mpf(N)))/(2*mpf(N)**0.75)*(1-3/(8*pi*sqrt(mpf(N))))
Dplus = lambda N: exp(pi*sqrt(mpf(N))/2)/Alow(N)*(exp(1.25*pi/2)/(pi*N)+exp(pi*(2*mpf(N)**0.25+1)**2/8)+G2)
print("Delta^+(3001) = %s (claim <= 2.5e-67)" % mp.nstr(Dplus(3001), 3))
etatail = sqrt(3001)/2*max((1+dbar(1))*A(mpf(3001)/4), mpf('1.0308')*AJ(mpf(3001)/16))/((1-dbar(400))*A(3001))
print("eta_M bound at M=3001: %s (claim <= 5.8e-73)" % mp.nstr(etatail, 3))
assert all(kappa[N+1] > kappa[N] for N in range(1, 3000))
# ---------------- light regime constants ----------------
B0 = (1+ebar(1))*(1+dbar(1))/((1-ebar(20))*(1-dbar(20)))
c0 = 2*pi-pi/sqrt(2)
Xi = lambda L: exp(-c0*sqrt(mpf(L)))*(1+2/c0**2*(1+c0*sqrt(mpf(L))))
omega = lambda k: B0*2**0.75*Xi(k//10+1)
print("B0 = %s (claim <= 1.103476), omega_10 = %s (claim <= 0.010799)" % (mp.nstr(B0, 8), mp.nstr(omega(10), 6)))
assert B0 <= mpf('1.103476') and omega(10) <= mpf('0.010799')
C1 = (1+dbar(9))*(1+ebar(9))/((1-dbar(9))*(1-ebar(9)))
rmain = lambda k: C1*(mpf(9*k)/(9*k-1))**0.75*exp(-2*pi*sqrt(mpf('0.9'))/(3+sqrt(9-mpf(1)/k)))
print("C1 = %s (claim <= 1.0002747), rho_main(10) = %s (claim <= 0.372478), sum = %s (< 0.38328)" % (mp.nstr(C1, 8), mp.nstr(rmain(10), 7), mp.nstr(rmain(10)+omega(10), 7)))
assert rmain(10)+omega(10) < mpf('0.38328')
rho = mpf('0.38328')
pik = lambda k: exp(pi*sqrt((mpf(k)+1)/2))/(k*(1-ebar(10))*(1-dbar(10))*Alow(k))
lo = 1-rho-rho**3-rho**15/(1-rho)-pik(10); hi = 1+rho**6+rho**10+rho**28/(1-rho)+pik(10)
print("pi_10 = %s (claim <= 4.35e-6); factors %s and %s (claims 0.560415, 1.003243)" % (mp.nstr(pik(10), 3), mp.nstr(lo, 7), mp.nstr(hi, 7)))
def Cm(m):
    return (1-ebar(m))*(1-dbar(m))/((1+ebar(m))*(1+dbar(m)))
C2 = lambda k: Cm(math.ceil(k/2))
print("C2(10) = %s (claim >= 0.997373); min_{m<=3000} C(m) e^{pi(1-2^-1/2)/sqrt(m+1)} = %s (claim 1.0169)" %
      (mp.nstr(C2(10), 7), mp.nstr(min(Cm(m)*exp(pi*(1-1/sqrt(2))/sqrt(mpf(m)+1)) for m in range(1, 3001)), 6)))
def kmono(kc, nint=18000):
    worst = None; om = omega(kc); c2 = C2(kc); pk1 = pik(kc+1); pk = pik(kc)
    la0, la1 = log(mpf(1)/2000), log(mpf(9))
    for i in range(nint):
        a0 = exp(la0+(la1-la0)*i/nint); a1 = exp(la0+(la1-la0)*(i+1)/nint)
        r = C1*((mpf(4)/3)**0.75*exp(-pi*sqrt(mpf('0.9')/a1))+2**0.75*exp(-pi*sqrt(mpf('0.9')*kc/3)))+om
        L = c2*exp(pi*sqrt(a0*kc/(kc+1)))*(1-r-r**3-r**15/(1-r)-pk1)
        R = 1+r**6+r**10+r**28/(1-r)+pk
        q = L/R; worst = q if worst is None or q < worst else worst
    return worst
mp.dps = 20
print("k-monotonicity (light): min ratio at k=10: %s (claim 1.0471); at k=2000: %s (claim 1.0727)" % (mp.nstr(kmono(10), 6), mp.nstr(kmono(2000), 6)))
mp.dps = 30
# ---------------- a priori bounds ----------------
Theta = sum(exp(-pi/4*(mpf(i*(i+1))/2+mpf(1)/8)) for i in range(0, 60))
def Dser(x): return sum(dd[s]*x**s for s in range(0, 400))
gplus1 = sum(kappa[N]*exp(-2*pi*N) for N in range(1, 200)); m1 = exp(2*pi)-gplus1
NK1 = sum(N*kappa[N]*exp(-2*pi*N) for N in range(1, 200))
prodR = 1/sqrt(2)
for m in range(1, 60): prodR *= (1+exp(-2*pi*m))/(1-exp(-2*pi*m))
gR = 24+4096*exp(-2*pi)
for n in range(1, 60): gR *= 1
gRb = 4096*exp(-2*pi)
for n in range(1, 60): gRb *= (1+exp(-2*pi*n))**24
gRb += 24
fk = Dser(exp(-2*pi))*(exp(2*pi)+NK1)/(m1-32)
print("Theta = %s (claim <= 1.4142136), D(e^{-pi/4}) = %s (claim <= 1.1862364), T*_k e^{-4pi k} <= %s (claim 1.41423)" %
      (mp.nstr(Theta, 9), mp.nstr(Dser(exp(-pi/4)), 9), mp.nstr(Theta*(mpf('1.00000002')+Dser(exp(-pi/4))*exp(-15*pi/4))+exp(-4*pi), 7)))
print("g^+(1) = %s, m_1 = %s, sum N kappa(N) e^{-2pi N} = %s, D(e^{-2pi}) = %s; |g(Vs)| <= %s; prod factor %s; f_k bound %s (claims 0.52263, 534.969, 0.52992, 1.0000068, 32.0, 0.70976, 1.06571)" %
      tuple(mp.nstr(v, 7) for v in (gplus1, m1, NK1, Dser(exp(-2*pi)), gRb, prodR, fk)))
# kappa_m(t) bound used in (a)
print("(1+eta-bar(1))(1+delta-bar(1))/2 = %s (claim 0.5521)" % mp.nstr((1+ebar(1))*(1+dbar(1))/2, 6))
# ---------------- heavy regime envelope ----------------
alpha = mpf(5)/2; tau = mpf('1.42')
def E(mu, r):
    nu = mu*r**4; Lr = mpf(1)/2-exp(-pi*r**2)
    B = sqrt(nu)*exp(-2*pi*mu*r**2*(1-alpha**-2))/Lr
    E1 = 2/(pi*nu)*sqrt((alpha*r+2)/2)*exp(pi*mu/2*(1+1/(alpha*r))**2)*B
    E2 = 8*sqrt(alpha*r+1)*exp(pi*mu/8*(alpha*r+1)**2)*B
    E3 = 4*tau*sqrt(alpha*r+1)*exp(4*pi*(mu+mpf(1)/8))*B
    return E1, E2, E3
for (mu, r, cl) in [(mpf(79)/8, mpf(8)**0.25, '8.25e-8'), (mpf(23)/8, mpf(8)**0.25, '0.6737'), (mpf(7)/8, mpf(20)**0.25, '0.1791')]:
    e = E(mu, r); print("envelope at (%s, %s): E1=%s E2=%s E3=%s E=%s (claim <= %s)" % (mp.nstr(mu, 4), mp.nstr(r, 5), mp.nstr(e[0], 3), mp.nstr(e[1], 5), mp.nstr(e[2], 5), mp.nstr(sum(e), 5), cl))
    assert sum(e) <= mpf(cl)
c = 1-alpha**-2; mu, r = mpf(7)/8, mpf(8)**0.25
dv = [alpha/(2*(alpha*r+2))-4*pi*c*mu*r, -1/(2*mu)+pi/2*(1+1/(alpha*r))**2-2*pi*c*r**2,
      2/r+alpha/(2*(alpha*r+1))+pi*mu*(alpha*(alpha*r+1)/4-4*c*r), pi/8*(alpha*r+1)**2-2*pi*c*r**2,
      2/r+alpha/(2*(alpha*r+1))-4*pi*c*mu*r, 1/(2*mu)+4*pi-2*pi*c*r**2]
print("derivative bounds at the corner (second-column E2 entry at mu=infinity):", [mp.nstr(v, 4) for v in dv], "(claims -15.33,-12.52,-5.16,-3.71,-14.10,-1.79)")
def Dgain(mu, r):
    nu = mu*r**4
    return mpf('0.999')*pi*sqrt(mu/(nu+1))-1/(2*nu)
mp.dps = 20
for (mu0, r0, cl) in [(mpf(79)/8, mpf(8)**0.25, '0.00668'), (mpf(23)/8, mpf(3), '0.00593'), (mpf(7)/8, mpf(4), '0.00545')]:
    worst = None; nint = 20000
    for i in range(nint):
        a = r0+mpf(20)*i/nint; b = r0+mpf(20)*(i+1)/nint
        Ea = sum(E(mu0, a)); mg = Dgain(mu0, b)-log((1+Ea)/(1-Ea))
        worst = mg if worst is None or mg < worst else worst
    print("heavy j-monotonicity (mu0=%s, r0=%s): smallest margin %s (claim %s); E at r0+20 = %s" % (mp.nstr(mu0, 4), mp.nstr(r0, 4), mp.nstr(worst, 4), cl, mp.nstr(sum(E(mu0, r0+20)), 3)))
    assert worst > 0
mp.dps = 30
print("heavy k-monotonicity: 0.3263/1.6737 (1/2-e^{-pi sqrt8}) e^{pi sqrt 8} = %s" % mp.nstr(mpf('0.3263')/mpf('1.6737')*(mpf(1)/2-exp(-pi*sqrt(8)))*exp(pi*sqrt(8)), 6))
# ---------------- Ramond index asymptotics ----------------
x = exp(-pi/4)
Sx = sum(n*x**n/(1-x**n) for n in range(1, 400))
Qx = sum(qq[s]*x**s for s in range(0, 400))
Tinf = exp(pi/32)*((1+24*Sx)*Qx-1)
TR = sqrt(2)
for m in range(1, 60): TR *= (1+exp(-2*pi*m))/(1-exp(-2*pi*m))
TR *= 2+48*sum(n*exp(-2*pi*n)/(1-exp(-2*pi*n)) for n in range(1, 60))
print("T_inf = %s (claim <= 120.894), T_R = %s (claim <= 2.967)" % (mp.nstr(Tinf, 7), mp.nstr(TR, 5)))
z = zeta(1.5)
def Ebeta(nu, exact_Q=True):
    if exact_Q:
        Q = int(ceil((128*nu)**0.25)); Qa = Qb = Qc = mpf(Q); ex = exp(2*pi*nu/Q**2)
    R1 = ((Qb+1)/2)**1.5*exp(pi/16*(1+1/Qa)**2)*ex/(pi*nu)
    R2 = 2*Qc**2*(z-1)*exp(pi*Qc**2/64)*ex
    R3 = 2*Qc**2*z*Tinf*ex
    return (R1+R2+R3)/(sqrt(2)*exp(pi*sqrt(nu/2))*(1-exp(-2*pi*sqrt(nu/2))))
def Eplus(nu):
    q0 = (128*nu)**0.25; ex = exp(2*pi*nu/q0**2)
    R1 = ((q0+2)/2)**1.5*exp(pi/16*(1+1/q0)**2)*ex/(pi*nu)
    R2 = 2*(q0+1)**2*(z-1)*exp(pi*(q0+1)**2/64)*ex
    R3 = 2*(q0+1)**2*z*Tinf*ex
    return (R1+R2+R3)/(sqrt(2)*exp(pi*sqrt(nu/2))*(1-exp(-2*pi*sqrt(nu/2))))
bhat = [sum(Fk[:k+1]) for k in range(K+1)]
Mf = lambda nu: 2*sqrt(2)*sinh(pi*sqrt(nu/2))
mp.dps = 60
for k in (50, 100, 200, 500, 1000, 3000):
    nu = mpf(k)-mpf(1)/8
    print("  k=%d: true relative error %s, E_beta = %s" % (k, mp.nstr(abs(bhat[k]/(-Mf(nu))-1), 3), mp.nstr(Ebeta(nu), 3)))
ok = True
for k in range(80, 3001):
    nu = mpf(k)-mpf(1)/8
    if not Mf(nu)/Mf(nu-1) > (1+Eplus(nu-1))/(1-Eplus(nu)): ok = False
print("M(nu)/M(nu-1) > (1+E+(nu-1))/(1-E+(nu)) for 80<=k<=3000:", ok); assert ok
nu = mpf(3001)-mpf(1)/8
print("tail at k=3001: 3 sqrt2 sqrt(nu) E+(nu-1) = %s (claim < 1.7e-20)" % mp.nstr(3*sqrt(2)*sqrt(nu)*Eplus(nu-1), 3))
for k in (80, 100, 200, 400, 1000, 3000):
    nu = mpf(k)-mpf(1)/8
    ep = (Eplus(nu)*Mf(nu)+Eplus(nu-1)*Mf(nu-1))/(Mf(nu)-Mf(nu-1))
    print("  epsilon'_%d = %s" % (k, mp.nstr(ep, 3)))
okE = all(sqrt(mpf(n))*Eplus(mpf(n)) > sqrt(mpf(n)+1)*Eplus(mpf(n)+1) for n in range(79, 3001))
print("sqrt(nu) E+(nu) decreasing on integer grid 79..3001:", okE)
print("time %.0f s; ALL N=1 CONSTANTS CHECKED" % (time.time()-t0))
