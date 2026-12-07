"""Envelopes of Theorems B(i), D(ii) and G (as stated in the paper) and the log-concavity criterion.
If p = M (1 + theta E) with E decreasing in n, then p(n)^2 > p(n-1) p(n+1) as soon as
   min_{xi in [nu-1, nu+1]} (-(log M)''(xi)) > 2 log((1+E_-)/(1-E_-)),   E_- = E at n-1."""
import flint
from flint import arb
flint.ctx.prec = 200
PI = arb.pi()
def sq(x): return arb(x).sqrt()
# ---- bosonic, eq. (g1:eq:Eenv)
def Tstar(k): return arb('1.003')*(4*PI*k).exp() + arb('1.002')*(PI*k).exp() + 1
def E_bos(mu, r):
    mu = arb(mu); r = arb(r); kap = arb('0.4999')*sq(2)
    E1 = 2*sq(r+2)/(arb('0.4999')*PI*sq(2)*sq(mu)*r**2)*(-2*PI*mu*(r**2-(1+1/r)**2)).exp()
    E2 = 8*sq(r+1)*sq(mu)*r**2/kap*(-PI/2*mu*(3*r+1)*(r-1)).exp()
    E3 = 4*sq(r+1)*sq(mu)*r**2/kap*Tstar(mu+arb(1)/24)*(-2*PI*mu*r**2).exp()
    return E1+E2+E3
# ---- N=1, eq. (g2:eq:Eenv)
def E_ns(mu, r):
    mu = arb(mu); r = arb(r); al = arb(5)/2; tau = arb('1.42'); nu = mu*r**4
    L = arb(1)/2 - (-PI*r**2).exp()
    B = sq(nu)*(-2*PI*mu*r**2*(1-1/al**2)).exp()/L
    E1 = 2/(PI*nu)*sq((al*r+2)/2)*(PI*mu/2*(1+1/(al*r))**2).exp()*B
    E2 = 8*sq(al*r+1)*(PI*mu/8*(al*r+1)**2).exp()*B
    E3 = 4*tau*sq(al*r+1)*(4*PI*(mu+arb(1)/8)).exp()*B
    return E1+E2+E3
# ---- Ramond, eq. (g3:eq:Eplus)
def E_ram(mu, r):
    mu = arb(mu); r = arb(r); c0 = 2*sq(2)-arb(2)/9; Ys = arb('1.002')
    E1 = 2*sq(2)/PI*sq(3*r+2)/(sq(mu)*r**2)*(PI*mu*((1+1/(3*r))**2-c0*r**2)).exp()
    E2 = 4*sq(2)*sq(3*r+1)*sq(mu)*r**2*(PI*mu*((3*r+1)**2/9-c0*r**2)).exp()
    E3 = 536*sq(3*r+1)*sq(mu)*r**2*(2*PI*Ys*(mu+arb(1)/8)-c0*PI*mu*r**2).exp()
    return E1+E2+E3
def L2(E): return 2*((1+E)/(1-E)).log()
# ---- main terms (exact) for the direct second difference
def logM_bos(k, n):
    mu = arb(k)-arb(1)/24; mup = arb(k)-arb(25)/24; nu = arb(n)+arb(1)/24
    x = 4*PI*sq(mu*nu)
    s = x.cosh() - (4*PI*sq(mup*nu)).cosh() if k >= 2 else x.cosh()
    return (sq(2/nu)*s).log()
def logM_ns(k, j):
    mu = arb(k)-arb(1)/8; mup = arb(k)-arb(9)/8; nu = arb(j)+arb(1)/8
    x = 2*PI*sq(mu*nu)
    s = x.cosh() - (2*PI*sq(mup*nu)).cosh() if k >= 2 else x.cosh()
    return (s/sq(nu)).log()
def logM_ram(k, n):
    mu = arb(k)-arb(1)/8; mup = arb(k)-arb(9)/8; n = arb(n)
    s = (2*PI*sq(2*mu*n)).cosh() + ((2*PI*sq(2*mup*n)).cosh() if k >= 2 else 0)
    return (s/sq(n)).log()
