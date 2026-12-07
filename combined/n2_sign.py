"""Conjecture g4:conj:sign:  (-1)^l c(n,l) > 0 whenever 4mn - l^2 > 0, for the nine extremal genera.
Part A (exact): the genus is built from its integral normal form (n2_normal_form.json) and every
  coefficient with 0 < D = 4mn-l^2 < N0(m) is checked.
Part B (rigorous analytic bound, arb ball arithmetic): for D >= N0(m),
  |c_mu(D) - (-1)^mu M(D)| <= E_other + E_rays + E_2 + E_3 < M(D),
  M(D) = (2m)^(-1/2) 2 pi (m^2/D)^(3/4) I_{-3/2}(pi sqrt D), via a Farey dissection of order Q.
Usage: python3 n2_sign.py"""
import json, math, time, sys
import flint
from flint import arb
from jacobi_lib import *
flint.ctx.prec = 300
NFall = json.load(open('n2_normal_form.json'))
LEVELS = [1, 2, 3, 4, 5, 7, 8, 11, 13]
PI = arb.pi()
def build(m, NQ):
    ctx = Ctx(NQ, max(m, 4))
    pm2 = phi_m21(ctx); p01 = phi_01(ctx); p03 = phi_03(ctx); p04 = phi_04(ctx); e4 = E4(ctx)
    p02 = phi_02(ctx, p01, pm2, e4)
    pw = {}
    def power(f, key, e):
        if (key, e) not in pw:
            pw[(key, e)] = one(ctx) if e == 0 else power(f, key, e-1)*f
        return pw[(key, e)]
    phi = None
    for (a, b, c, d), y in NFall[str(m)]:
        term = power(p01, 1, a)*power(p02, 2, b)*power(p03, 3, c)*power(p04, 4, d)*y
        phi = term if phi is None else phi + term
    return ctx, phi, (pm2, p01, p02, p03, p04, e4)
def polar_data(m):
    """list of (l, n, N=4mn-l^2, c) for (l,n) in the polar region with c != 0 (from W_m)."""
    NQ = m//4 + 1
    ctx = Ctx(NQ, max(m, 4)); Wm = W_ext(ctx, m)
    out = []
    for l in range(1, m+1):
        for n in range(0, NQ+1):
            if 4*m*n - l*l < 0 and Wm.coeff(n, l) != 0:
                out.append((l, n, 4*m*n - l*l, Wm.coeff(n, l)))
    return out
def Iminus32(x):   # I_{-3/2}(x) = sqrt(2/(pi x)) (sinh x - cosh x / x)
    return (2/(PI*x)).sqrt()*(x.sinh() - x.cosh()/x)
def Iplus32(x):
    return (2/(PI*x)).sqrt()*(x.cosh() - x.sinh()/x)
# ---------- majorants at |q| = e^{-pi}, z real
def majorants():
    x = (-PI).exp()
    A4 = arb(1); A2 = arb(1); Pp = arb(0); E4p = arb(1)
    NT = 60
    for n in range(1, NT+1):
        xn = x**n
        A4 *= ((1+xn)/(1-xn))**4; A2 *= ((1+xn)/(1-xn))**2
        sig = sum(d for d in range(1, n+1) if n % d == 0); sig3 = sum(d**3 for d in range(1, n+1) if n % d == 0)
        Pp += 4*sig*xn; E4p += 240*sig3*xn
    # tails: for n > NT, log((1+t)/(1-t)) <= 3t for t <= 1/2; sigma(n) <= n^2, sigma3(n) <= n^4
    tail = arb(0)
    for n in range(NT+1, NT+200): tail += x**n
    tail += x**(NT+200)/(1-x)     # crude, sum_{n>=NT+200} x^n
    A4 *= (12*tail).exp(); A2 *= (6*tail).exp()
    t2 = sum((arb(n)**4)*x**n for n in range(NT+1, NT+400))
    # remaining tail sum_{n >= NT+400} n^4 x^n <= (NT+400)^4 x^(NT+400) / (1 - 2x)  (ratio of consecutive terms < 2x)
    t2 += arb(NT+400)**4*x**(NT+400)/(1-2*x)
    Pp += 4*t2; E4p += 240*t2      # sigma(n) <= n^2 <= n^4, sigma_3(n) <= n^4
    pm2 = 4*A4; F = A4
    p01 = pm2 + 12*F + 12*pm2*Pp
    p02 = (p01**2 + E4p*pm2**2)/24
    p03 = 4*A4; p04 = 3*A2
    return p01, p02, p03, p04
MAJ = majorants()
def phi_max(m):
    p01, p02, p03, p04 = MAJ
    s = arb(0)
    for (a, b, c, d), y in NFall[str(m)]:
        s += abs(y)*p01**a*p02**b*p03**c*p04**d
    return s
def envelope_terms(m, D, Pol, T, Q=None):
    """rigorous upper bounds for the error terms at the integer D > 0, Farey order Q."""
    D = arb(D); t = D.sqrt()
    if Q is None:
        Q = max(2, math.ceil(math.sqrt(2*float(t.mid())/m)))
    Q = arb(Q); y = 1/Q**2; th0 = 1/(Q+1)
    sq2m = (2*arb(m)).sqrt()
    M = 2*PI/sq2m*(arb(m)**2/D)**arb(0.75)*Iminus32(PI*t)
    b = PI*D/(2*m)
    Eo = arb(0); Er = arb(0); E2 = arb(0)
    for (l, n, N, c) in Pol:
        mult = 1 if l == m else 2
        a = PI*abs(N)/(2*m)
        xnu = PI/m*(abs(N)*D).sqrt()
        if not (l == m and n == 0):
            Eo += mult*abs(c)/sq2m*2*PI*(abs(N)/D)**arb(0.75)*abs(Iminus32(xnu))
        ray = 2*(a*(1+1/Q)**2).exp()*((b*y).exp()/b + arb(0.5)*PI.sqrt()/b**arb(1.5) + th0.sqrt()/b)
        Er += mult*abs(c)/sq2m*ray
        E2 += mult*abs(c)*(2*PI*abs(N)*Q**2/(16*m)).exp()
    pref = arb(2)**arb(0.25)/Q.sqrt()*(2*PI*D*y/(4*m)).exp()
    E2 = pref*E2
    E3 = pref*T
    return M, Eo, Er, E2, E3
def Tbound(m, Pol):
    B = phi_max(m)
    hn = (2*arb(m)).sqrt()*(PI*m/4).exp()*B
    Pn = arb(0)
    for (l, n, N, c) in Pol:
        mult = 1 if l == m else 2
        Pn += mult*abs(c)*(PI*abs(N)/(4*m)).exp()
    return hn + Pn, B
if __name__ == "__main__":
    t0 = time.time()
    N0 = {1: 700, 2: 900, 3: 1100, 4: 1300, 5: 1500, 7: 1800, 8: 2000, 11: 2600, 13: 3000}
    if len(sys.argv) > 1 and sys.argv[1] == 'explore':
        for m in LEVELS:
            Pol = polar_data(m); T, B = Tbound(m, Pol)
            for D in [200, 400, 800, 1200, 1600, 2000, 3000, 5000]:
                M, Eo, Er, E2, E3 = envelope_terms(m, D, Pol, T)
                r = (Eo+Er+E2+E3)/M
                print(m, D, "ratio", r.str(3, radius=False), " Eo/M", (Eo/M).str(2, radius=False), "E2/M", (E2/M).str(2, radius=False), "E3/M", (E3/M).str(2, radius=False))
        sys.exit()
