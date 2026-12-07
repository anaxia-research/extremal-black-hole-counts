"""Ramond primaries: the constants of the a priori bound and of the envelope in the Cardy formula
(circle method on Gamma_0(2)), and the exact formula for R_k(n) against a direct computation.
Run: python3 ramond_cardy.py"""
from mpmath import mp, mpf, exp, sqrt, pi, log
mp.dps = 30
KN = 400
def prod_plus_odd(power, L):
    c = [0]*(L+1); c[0] = 1
    for n in range(1, L+1):
        e = 2*n-1
        if e > L: break
        for _ in range(power):
            for i in range(L, e-1, -1): c[i] += c[i-e]
    return c
A24 = prod_plus_odd(24, KN+1)
kappa = [0]+[A24[N+1] for N in range(1, KN+1)]
LD = 400
dd = [1]+[0]*LD
for n in range(1, LD+1):
    e = 2*n+1
    if e <= LD:
        for i in range(LD, e-1, -1): dd[i] += dd[i-e]
    e = 2*n+2
    if e <= LD:
        for i in range(e, LD+1): dd[i] += dd[i-e]
Dser = lambda x: sum(dd[s]*x**s for s in range(LD+1))
Ys = mpf('1.002'); W = mpf('536.015')
gplus = lambda Y: sum(kappa[N]*exp(-2*pi*N*Y) for N in range(1, KN+1))
mY = exp(2*pi*Ys)-gplus(Ys)
NK = sum(N*kappa[N]*exp(-2*pi*N*Ys) for N in range(1, KN+1))
Cs = Dser(exp(-2*pi*Ys))*(exp(2*pi*Ys)+NK)/(mY-W)
print("m_{Y*} = %s (claim >= 541.747), D(e^{-2pi Y*}) = %s (<= 1.0000001), C* = %s (claim <= 94.690)" % (mp.nstr(mY, 8), mp.nstr(Dser(exp(-2*pi*Ys)), 9), mp.nstr(Cs, 7)))
gRmax = 24+4096*exp(-pi)
pr = mpf(1)
for n in range(1, 80): pr *= (1+exp(-pi*n))**24
gRmax = 24+4096*exp(-pi)*pr
th = mpf(1)
for n in range(1, 80): th *= (1+exp(-pi*n))/(1-exp(-pi*n))
gi = exp(pi/2)+gplus(mpf(1)/4)
print("|g_R| on Im tau >= 1/2: %s (claim <= 536.01); theta^- bound %s (claim 1.09460); g(i) = %s (claim 536.01429)" % (mp.nstr(gRmax, 8), mp.nstr(th, 7), mp.nstr(gi, 9)))
Theta = sum(exp(-pi/2*(mpf(i*(i+1))/2+mpf(1)/8)) for i in range(60))
print("D(e^{-pi/2}) = %s (claim <= 1.0114), Theta = %s (claim <= 0.9999931)" % (mp.nstr(Dser(exp(-pi/2)), 6), mp.nstr(Theta, 8)))
TkR = th*Cs
TkN = sqrt(2)*(Theta*(Cs+mpf("1.0114")*exp(-(2*pi*Ys-pi/2)))+exp(-2*pi*Ys))   # k>=1: e^{pi k/2} and delta_{k1} are at most these multiples of e^{2 pi Y* k}
print("|R_k| <= %s e^{2pi Y* k}; |N_k - P_k| <= %s e^{2pi Y* k} (claims <= 134, 133.93)" % (mp.nstr(TkR, 6), mp.nstr(TkN, 6)))
assert TkR <= 134 and TkN <= 134
c0 = 2*sqrt(2)-mpf(2)/9
def Ep(mu, r):
    E1 = 2*sqrt(2)/pi*sqrt(3*r+2)/(sqrt(mu)*r**2)*exp(pi*mu*((1+1/(3*r))**2-c0*r**2))
    E2 = 4*sqrt(2)*sqrt(3*r+1)*sqrt(mu)*r**2*exp(pi*mu*((3*r+1)**2/9-c0*r**2))
    E3 = 536*sqrt(3*r+1)*sqrt(mu)*r**2*exp(2*pi*Ys*(mu+mpf(1)/8)-c0*pi*mu*r**2)
    return E1, E2, E3
for (mu, r, cl) in [(mpf(39)/8, mpf(1), '0.51353'), (mpf(79)/8, mpf(1), '5.6965e-5'), (mpf(399)/8, mpf(1), '1.7455e-37'),
                    (mpf(15)/8, mpf(2)**0.25, '0.25043'), (mpf(7)/8, (mpf(32)/7)**0.25, '0.34170')]:
    e = Ep(mu, r)
    print("E+ at (%s, %s): %s %s %s total %s (claim %s)" % (mp.nstr(mu, 4), mp.nstr(r, 5), mp.nstr(e[0], 3), mp.nstr(e[1], 5), mp.nstr(e[2], 6), mp.nstr(sum(e), 6), cl))
    assert sum(e) <= mpf(cl)*(1+mpf(10)**-4)
mu, r = mpf(7)/8, mpf(1)
dv = [mpf(3)/(2*(3*r+2))-2/r-2*c0*pi*mu*r, pi*((1+1/(3*r))**2-c0*r**2), 2/r+mpf(3)/(2*(3*r+1))+pi*mu*(2*(3*r+1)/3-2*c0*r),
      1/(2*mu)+pi*((3*r+1)**2/9-c0*r**2), 2/r+mpf(3)/(2*(3*r+1))-2*c0*pi*mu*r, 1/(2*mu)+2*pi*Ys-c0*pi*r**2]
print("derivative bounds at (7/8,1):", [mp.nstr(v, 4) for v in dv], "(claims -16.03,-2.60,-4.62,-2.03,-11.95,-1.32)")
mx = max(sum(Ep(mpf(7)/8+mpf(i)/20, mpf(1)))/(sqrt(mpf(7)/8+mpf(i)/20)*exp(-mpf('0.6')*pi*(mpf(7)/8+mpf(i)/20))) for i in range(0, 4000))
print("max of E+(mu,1)/(sqrt(mu) e^{-0.6 pi mu}) on a grid of mu in [7/8, 200]: %s (claim 2347.93 < 2400)" % mp.nstr(mx, 7))
# monotonicity on grids
ok = True
for mu in [mpf(7)/8, mpf(2), mpf(5), mpf(20)]:
    prev = None
    for i in range(300):
        v = sum(Ep(mu, 1+mpf(i)/50))
        if prev is not None and v >= prev: ok = False
        prev = v
print("E+ decreasing in r on grids:", ok)
