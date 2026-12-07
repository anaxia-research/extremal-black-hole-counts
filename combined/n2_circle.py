"""Explicit circle method for the even-level constraints of the N=2 problem (Theorem on the
asymptotics of L(m), R_1(m), R_2(m)): evaluates every error term of the proof at N = 20000 and on a
logarithmic grid of N up to 10^24 (mpmath, 50 digits).  Run: python3 n2_circle.py"""
from mpmath import mp, mpf, exp, sqrt, pi, besseli, cos, erf, tanh, log, binomial, factorial
mp.dps = 50
NS = 400
def series_G(n):
    c = [0]*(n+1); c[0] = 1
    for e in [2*k-1 for k in range(1, n+1) for _ in range(2)]+[4*k for k in range(1, n//4+1) for _ in range(2)]:
        if e > n: continue
        for i in range(e, n+1): c[i] += c[i-e]
    return c
def mul(a, b, n):
    c = [0]*(n+1)
    for i, x in enumerate(a[:n+1]):
        if x:
            for j, y in enumerate(b[:n+1-i]): c[i+j] += x*y
    return c
G = series_G(NS)
t4 = [0]*(NS+1); t2h = [0]*(NS+1)
k = 0
while k*k <= NS: t4[k*k] += 1 if k == 0 else 2*(-1)**k; k += 1
k = 0
while k*(k+1) <= NS: t2h[k*(k+1)] += 2; k += 1
T4 = mul(mul(t4, t4, NS), mul(t4, t4, NS), NS); T2h4 = mul(mul(t2h, t2h, NS), mul(t2h, t2h, NS), NS)
T = [T4[i]-(T2h4[i-1] if i >= 1 else 0) for i in range(NS+1)]
GT = mul(G, T, NS)
U = [0]*(NS+1)
for kk in range(1, NS+1, 2):
    j = 1
    while kk*j <= NS: U[kk*j] += (-1)**(j-1)*j; j += 1
r0 = exp(-pi/2)
def CF(c): return sum(abs(c[n])*r0**(n-1) for n in range(1, NS+1))
CG, CGT, CU = CF(G), CF(GT), CF(U)
sig = [0]*(NS+1)
for d in range(1, NS+1):
    for m in range(d, NS+1, d): sig[m] += d
CUsig = sum(sig[n]*r0**(n-1) for n in range(1, NS+1))
Gmax = 1+CG*r0; GTmax = abs(GT[0])+CGT*r0
print("C_G = %s, G_max = %s, C_GT = %s, (GT)_max = %s, C_U = %s (sigma bound %s)" % tuple(mp.nstr(v, 8) for v in (CG, Gmax, CGT, GTmax, CU, CUsig)))
# tails beyond n=400 are below 1e-40: coefficients <= those of prod(1-s^n)^{-8} < exp(4 pi sqrt(n/3)), r0^n = exp(-pi n/2)
tail = sum(exp(4*pi*sqrt(mpf(n)/3)-pi*n/2)*exp(pi/2) for n in range(NS+1, NS+400))
print("tail bound beyond n=400: %s" % mp.nstr(tail, 3))
CG += tail; CGT += tail; CUsig += tail
def bounds(N, which):
    N = mpf(N); eps = 1/(2*sqrt(N)); z = pi*sqrt(N); delta = sqrt(2*eps-eps**2); omega = sqrt(2*eps)
    r = exp(-pi*eps)
    if which == 'L': a, j0, Malpha, CH, Hmax = -pi/2, 0, 2*exp(pi/8), CGT, GTmax
    if which == 'R2': a, j0, Malpha, CH, Hmax = mpf(1)/8, 1, exp(pi/8)/(4*pi), CG, Gmax
    if which == 'R1': a, j0, Malpha, CH, Hmax = pi/4, 2, exp(pi/8)/2, CG, Gmax
    J = j0+1
    M = abs(a)*pi*eps**J*besseli(J, z)
    x0 = z**(-mpf(1)/4)
    QJ = cos(J*x0)*erf(z**(mpf(1)/4)/sqrt(2))-sqrt(2*pi*z)*exp(-z*(1-cos(x0)))
    Mlow = abs(a)*pi*eps**J*exp(z)/sqrt(2*pi*z)*QJ
    assert Mlow <= M
    eNe = exp(pi*N*eps)
    Eray = abs(a)*exp(pi/8)*eNe*(eps*(eps+delta)**j0+sum(binomial(j0, i)*delta**(j0-i)*factorial(i)/(pi*N)**(i+1) for i in range(j0+1)))
    CJ = Malpha*2**J/(1-2*omega)
    KJ = 2**(mpf(J)/2)*eps**(J+1)*sqrt(8*eps)*exp(pi/(4*eps))+2*delta*(2*eps)**(mpf(J)/2)*exp(pi/(8*eps))
    ET = CJ*Hmax*eNe*KJ/2
    EH = delta*abs(a)*omega**j0*CH*exp(-3*pi/8)*eNe
    Eb = 2*delta*CUsig*Gmax*exp(-3*pi/8)*eNe if which == 'R2' else mpf(0)
    ar = 1/r-r; br = 1/r+r; th = pi*delta
    Dmin = 1/ar-ar*cos(th)/(ar**2*cos(th)**2+br**2*(1-cos(th)**2))
    th3 = (1+3*exp(-pi/eps))/sqrt(eps)        # theta3(r) <= eps^{-1/2}(1+3e^{-pi/eps})
    Gr = eps*exp(pi/(4*eps))*(1+CG*exp(-pi/eps))
    A = {'L': 4/(1-r)*th3**4, 'R2': 2/((1-r)*8*eps**2), 'R1': 4/(1-r)**3}[which]
    Emin = A*Gr*exp(-2*Dmin)*eNe
    extra = 24*N if which == 'L' else 0
    tot = (Eray+ET+EH+Eb+Emin+extra)/Mlow
    return dict(Eray=Eray/Mlow, ET=ET/Mlow, EH=EH/Mlow, Eb=Eb/Mlow, Emin=Emin/Mlow, extra=extra/Mlow, total=tot, QJ=QJ, epsDmin=eps*Dmin)
claims = {'L': 0.271, 'R2': 0.082, 'R1': 0.264}
for w in ('L', 'R2', 'R1'):
    b = bounds(20000, w)
    print("%-2s at N=20000: Q_J=%s  E_ray=%s E_T=%s E_H=%s E_beta=%s E_min=%s 24N=%s  total=%s (claimed <= %s)  eps*Dmin=%s" %
          (w, mp.nstr(b['QJ'], 5), mp.nstr(b['Eray'], 2), mp.nstr(b['ET'], 5), mp.nstr(b['EH'], 2), mp.nstr(b['Eb'], 2),
           mp.nstr(b['Emin'], 2), mp.nstr(b['extra'], 2), mp.nstr(b['total'], 5), claims[w], mp.nstr(b['epsDmin'], 6)))
    assert b['total'] <= claims[w]
    mx = max(bounds(mpf(10)**(mpf(4.30103)+i*(24-4.30103)/199), w)['total'] for i in range(200))
    print("   max of the total ratio on a log grid of 200 values of N in [2e4, 1e24]: %s" % mp.nstr(mx, 6))
    assert mx <= claims[w]
print("ALL CIRCLE-METHOD BOUNDS HOLD")
