"""Heavy-regime log-concavity (computational part of Theorems LC-B, LC-NS, LC-R).
(a) direct check, for k <= K1 and n0(k) <= n <= N1, of  -Delta^2 log M(n) > 2 log((1+E)/(1-E)), E at n-1;
(b) for k <= K1 and n > N1: E(mu,r) r^6 decreasing in r gives a normalised inequality monotone in r,
    checked at r1 = r(N1);
(c) for k > K1: E(mu,r) <= E(mu0,r0) e^{-lam(mu-mu0)} (r0/r)^6, normalised inequality checked at (mu0,r0).
Derivative bounds (lam, and d log E/dr <= -6/r) are those of Lemmas g1:lem:envelope, g2:lem:envelope,
g3:lem:envelope; their corner values are recomputed in envelope_derivs() below."""
import time, sys
from lc_envelopes import *
t0 = time.time()
def L4(E): return 4*E/(1-E)          # >= 2 log((1+E)/(1-E))
FAM = {
 'bos': dict(E=E_bos, lM=logM_bos, mu=lambda k: arb(k)-arb(1)/24, nu=lambda n: arb(n)+arb(1)/24,
             a=PI, start=lambda k: 8*k+1, lam=arb('1.79'), r0=arb(8)**arb(0.25), K1=40, N1=1500),
 'ns':  dict(E=E_ns, lM=logM_ns, mu=lambda k: arb(k)-arb(1)/8, nu=lambda n: arb(n)+arb(1)/8,
             a=PI/2, start=lambda k: (8*k+1 if k >= 3 else 20*k+1), lam=arb('1.79'), r0=arb(8)**arb(0.25), K1=40, N1=1500),
 'ram': dict(E=E_ram, lM=logM_ram, mu=lambda k: arb(k)-arb(1)/8, nu=lambda n: arb(n),
             a=None, start=lambda k: k+1, lam=arb('1.32'), r0=arb(1), K1=60, N1=1500),
}
# finite exceptions (verified exactly in lc_finite.py): bos k=1 n<=12; ns k=1 j<=43, k=3 j<=29, k=4 j<=35; ram k<=5 n<=6
EXC = {('bos', 1): 12, ('ns', 1): 43, ('ns', 3): 29, ('ns', 4): 35, ('ram', 1): 6, ('ram', 2): 5, ('ram', 3): 5, ('ram', 4): 5, ('ram', 5): 6}
def rhs_norm_bc(fam, k, mu, num):
    """lower bound of mu r_-^6 * min_{xi in [num, num+2]} (-(log M)''(xi)), num = nu_{n-1} = mu r_-^4 (bosonic, N=1)."""
    a = FAM[fam]['a']
    if k >= 2:
        return a*(1+2/num)**arb(-1.5) - 1/(2*(mu*num).sqrt())
    A = 4*a*mu.sqrt()                           # A = 4 pi sqrt(mu) (bos) or 2 pi sqrt(mu) (ns)
    x = A*num.sqrt()
    sech2 = 1/x.cosh()**2
    return a*(1+2/num)**arb(-1.5)*x.tanh() - (A**2/4)*sech2*num.sqrt()/mu.sqrt() - 1/(2*(mu*num).sqrt())
def rhs_norm_ram(k, mu, num):
    """Ramond: lower bound of mu r_-^6 min_{xi in [num, num+2]} (-(log M^R)''(xi)), num = n-1."""
    A = 2*PI*(2*mu).sqrt()
    um = num.sqrt()
    if k == 1:
        x = A*um
        return (A/(4*mu.sqrt()))*x.tanh()*(1+2/num)**arb(-1.5) - A**2/(4*x.cosh()**2)*um/mu.sqrt() - 1/(2*(mu*num).sqrt())
    Ap = 2*PI*(2*(mu-1)).sqrt(); B = (A+Ap)/2; C = (A-Ap)/2
    t1 = (B/(4*mu.sqrt()))*(B*um).tanh()*(1+2/num)**arb(-1.5)
    t2 = (B**2/(B*um).cosh()**2 + C**2/(C*um).cosh()**2)*um/(4*mu.sqrt())
    return t1 - t2 - 1/(2*(mu*num).sqrt())
def rhs_norm(fam, k, mu, num):
    return rhs_norm_ram(k, mu, num) if fam == 'ram' else rhs_norm_bc(fam, k, mu, num)
def envelope_derivs():
    """corner values of the derivative bounds used for (b) and (c)."""
    out = {}
    r = arb(8)**arb(0.25); mu = arb(23)/24
    # bosonic (Lemma g1:lem:envelope): d_mu log E_1 <= -2pi(r^2-(1+1/r)^2); E_2: 1/(2mu) - pi/2 (3r+1)(r-1); E_3: 1/(2mu)+4pi-2pi r^2
    out['bos_dmu'] = max(float((-2*PI*(r**2-(1+1/r)**2)).upper()), float((1/(2*mu)-PI/2*(3*r+1)*(r-1)).upper()), float((1/(2*mu)+4*PI-2*PI*r**2).upper()))
    # r-derivative: algebraic parts <= 1/(2(r+1)) + 2/r, exponential parts <= -12 (paper) ; we recompute the exponential parts
    e1 = 2*PI*mu*(2*r+2*(1+1/r)/r**2); e2 = PI/2*mu*(6*r-2); e3 = 4*PI*mu*r
    out['bos_dr'] = float((1/(2*(r+1))+2/r - min(e1, e2, e3) + 6/r).upper())   # must be < 0 (includes +6/r)
    # N=1 (Lemma g2:lem:envelope): corner values at (7/8, 8^(1/4)) ; mu-derivative of E_1 bounded by its mu->infinity limit
    al = arb(5)/2; c = 1-1/al**2; mu = arb(7)/8
    d = [al/(2*(al*r+2)) - 4*PI*c*mu*r,
         PI/2*(1+1/(al*r))**2 - 2*PI*c*r**2,
         2/r + al/(2*(al*r+1)) + PI*mu*(al*(al*r+1)/4-4*c*r),
         1/(2*mu) + PI/8*(al*r+1)**2 - 2*PI*c*r**2,
         2/r + al/(2*(al*r+1)) - 4*PI*c*mu*r,
         1/(2*mu) + 4*PI - 2*PI*c*r**2]
    out['ns_dmu'] = max(float(d[1].upper()), float(d[3].upper()), float(d[5].upper()))
    out['ns_dr'] = max(float(d[0].upper()), float(d[2].upper()), float(d[4].upper())) + float((6/r).upper())
    # Ramond (Lemma g3:lem:envelope) at (7/8,1) for mu ; r-derivative at (15/8, 1) (k >= 2) and at (7/8, 1.2) (k = 1)
    c0 = 2*arb(2).sqrt()-arb(2)/9; Ys = arb('1.002')
    def ramd(mu, r):
        return [3/(2*(3*r+2)) - 2/r - 2*c0*PI*mu*r, PI*((1+1/(3*r))**2 - c0*r**2),
                2/r + 3/(2*(3*r+1)) + PI*mu*(2*(3*r+1)/3 - 2*c0*r), 1/(2*mu) + PI*((3*r+1)**2/9 - c0*r**2),
                2/r + 3/(2*(3*r+1)) - 2*c0*PI*mu*r, 1/(2*mu) + 2*PI*Ys - c0*PI*r**2]
    d = ramd(arb(7)/8, arb(1))
    out['ram_dmu'] = max(float(d[1].upper()), float(d[3].upper()), float(d[5].upper()))
    d2 = ramd(arb(15)/8, arb(1)); out['ram_dr_k2'] = max(float(x.upper()) for x in (d2[0], d2[2], d2[4])) + 6.0
    d1 = ramd(arb(7)/8, arb('1.2')); out['ram_dr_k1'] = max(float(x.upper()) for x in (d1[0], d1[2], d1[4])) + 6/1.2
    return out
if __name__ == "__main__":
    D = envelope_derivs()
    print("derivative bounds (must be <= -lam resp. < 0):", {k: round(v, 3) for k, v in D.items()})
    assert D['bos_dmu'] <= -1.79 and D['bos_dr'] < 0 and D['ns_dmu'] <= -1.79 and D['ns_dr'] < 0
    assert D['ram_dmu'] <= -1.32 and D['ram_dr_k2'] < 0 and D['ram_dr_k1'] < 0
    ALL = True
    for fam in ('bos', 'ns', 'ram'):
        F = FAM[fam]; E = F['E']; K1 = F['K1']; N1 = F['N1']
        bad = []
        for k in range(1, K1+1):
            mu = F['mu'](k)
            n0 = max(F['start'](k), EXC.get((fam, k), 0)+1)
            for n in range(n0, N1+1):
                r = (F['nu'](n-1)/mu)**arb(0.25)
                e = E(mu, r)
                d2 = 2*F['lM'](k, n) - F['lM'](k, n-1) - F['lM'](k, n+1)
                if not (e < 1 and d2 > L4(e)): bad.append((k, n))
            # (b) tail n > N1
            num1 = F['nu'](N1)            # nu_{n-1} for n = N1+1
            r1 = (num1/mu)**arb(0.25)
            if fam == 'ram' and k == 1: assert r1 > arb('1.2')
            e1 = E(mu, r1)
            lhs = L4(e1)*mu*r1**6       # >= 2 log(...) * mu r^6 for all r >= r1 (E r^6 decreasing)
            if not (lhs < rhs_norm(fam, k, mu, num1)): bad.append((k, 'tail'))
        # (c) k > K1
        mu0 = F['mu'](K1+1); r0 = F['r0']; e0 = E(mu0, r0); lam = F['lam']
        lhs = L4(e0)*mu0*r0**6           # mu e^{-lam(mu-mu0)} decreasing for mu >= 1/lam
        num0 = mu0*r0**4
        if fam == 'ram':
            # uniform lower bound for mu >= mu0, r >= 1 (no monotonicity in mu of the sech^2(C u) term needed):
            A0 = 2*PI*(2*mu0).sqrt(); B0 = (A0 + 2*PI*(2*(mu0-1)).sqrt())/2
            t1 = (B0/(4*mu0.sqrt()))*(B0*mu0.sqrt()).tanh()*(1+2/mu0)**arb(-1.5)
            tC = PI**2/(8*(mu0-1))/(PI/arb(2).sqrt()).cosh()**2
            # B-part: B^2 sech^2(B u) u/(4 sqrt mu) <= 8 pi^2 mu r^2 e^{-2 B sqrt(mu) r^2}, B sqrt(mu) >= 2 pi sqrt(2 mu (mu-1)); decreasing
            tB = 8*PI**2*mu0*(-2*2*PI*(2*mu0*(mu0-1)).sqrt()).exp()
            rhs = t1 - tC - tB - 1/(2*mu0)
        else:
            rhs = rhs_norm(fam, K1+1, mu0, num0)
        okc = bool(lhs < rhs) and bool(mu0*lam > 1)
        ALL &= (not bad) and okc
        print("%s: (a)+(b) k <= %d: failures %s ; (c) k > %d: lhs %s < rhs %s : %s   [%.0f s]" % (fam, K1, bad[:8], K1, lhs.str(3, radius=False), rhs.str(3, radius=False), okc, time.time()-t0), flush=True)
    print("HEAVY-REGIME LOG-CONCAVITY VERIFIED:", ALL)
