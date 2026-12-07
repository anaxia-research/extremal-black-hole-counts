"""Proof of g4:conj:sign (computational part).  See n2_sign.py for the error terms.
For each level m:
 (A) exact check of (-1)^l c(n,l) > 0 for all (n,l) with 0 < D = 4mn - l^2 < N0(m)  (and every D
     reachable with n <= nmax);
 (B) for every real t in [sqrt(N0), TBIG] (subintervals [ta,tb]) a rigorous upper bound of
     (E_other+E_rays+E_2+E_3)/M valid for all integers D with sqrt(D) in [ta,tb];
 (C) for t >= TBIG each term of the envelope is C t^p exp(-alpha t + beta sqrt t) with negative
     logarithmic derivative, and the sum at TBIG is < 1."""
import math, time
from n2_sign import *
N0 = {1: 200, 2: 200, 3: 200, 4: 200, 5: 200, 7: 450, 8: 450, 11: 900, 13: 900}
TBIG = arb(400)
def interval_ratio(m, ta, tb, Pol, T):
    ta = arb(ta); tb = arb(tb); sq2m = (2*arb(m)).sqrt()
    # lower bound of M on [ta,tb]
    xa = PI*ta; xb = PI*tb
    Mlow = 2*PI/sq2m*arb(m)**arb(1.5)*tb**arb(-1.5)*(2/(PI*xb)).sqrt()*(xa.sinh() - xa.cosh()/xa)
    Eo = arb(0); Er = arb(0); S2 = arb(0)
    for (l, n, N, c) in Pol:
        mult = 1 if l == m else 2
        lam = arb(abs(N)).sqrt()/m
        a = PI*abs(N)/(2*m)
        if not (l == m and n == 0):
            x_a = lam*PI*ta; x_b = lam*PI*tb
            Eo += mult*abs(c)/sq2m*2*PI*(arb(abs(N))/ta**2)**arb(0.75)*(2/(PI*x_a)).sqrt()*x_b.cosh()*(1+1/x_a)
        b_a = PI*ta**2/(2*m)
        Er += mult*abs(c)/sq2m*2*(9*a/4).exp()*((PI*tb/4).exp()/b_a + arb(0.5)*PI.sqrt()/b_a**arb(1.5) + (1/arb(3)).sqrt()/b_a)
        S2 += mult*abs(c)*(2*PI*abs(N)*((2*tb/m).sqrt()+1)**2/(16*m)).exp()
    pref = arb(2)**arb(0.25)*(2*ta/m)**arb(-0.25)*(PI*tb/4).exp()
    return (Eo + Er + pref*S2 + pref*T)/Mlow
def tail_ok(m, Pol, T, t):
    """terms for t >= TBIG; returns (sum of bounds at t, all log-derivatives negative)."""
    t = arb(t); sq2m = (2*arb(m)).sqrt()
    # M >= m t^-2 e^{pi t} (1 - 3/(pi t))
    corr = 1 - 3/(PI*t)
    terms = []   # (C, p, alpha, beta): bound C t^p exp(-alpha t + beta sqrt t), valid for all t' >= t
    for (l, n, N, c) in Pol:
        mult = 1 if l == m else 2
        lam = arb(abs(N)).sqrt()/m
        a = PI*abs(N)/(2*m)
        if not (l == m and n == 0):
            # Eo term: mult|c|/sq2m 2pi |N|^{3/4} t^{-3/2} sqrt(2/(pi^2 lam t)) cosh(lam pi t)(1+1/(lam pi t))
            #        <= mult|c|/sq2m 2pi |N|^{3/4} sqrt(2/(pi^2 lam)) (1+1/(lam pi TBIG)) t^{-2} e^{lam pi t}
            C = mult*abs(c)/sq2m*2*PI*arb(abs(N))**arb(0.75)*(2/(PI**2*lam)).sqrt()*(1+1/(lam*PI*t))/(m*corr)
            terms.append((C, arb(0), PI*(1-lam), arb(0)))
        # Er: mult|c|/sq2m 2 e^{9a/4} (e^{pi t/4} 2m/(pi t^2) + ...) <= mult|c|/sq2m 2 e^{9a/4} 3 * 2m/(pi t^2) e^{pi t/4}
        C = mult*abs(c)/sq2m*2*(9*a/4).exp()*3*2*m/PI/(m*corr)
        terms.append((C, arb(0), 3*PI/4, arb(0)))
        # E2: 2^{1/4}(2t/m)^{-1/4} e^{pi t/4} mult|c| exp(2pi|N|(2t/m + 2 sqrt(2t/m) + 1)/(16m)) / (m t^-2 e^{pi t})
        g = 2*PI*abs(N)/(16*m)
        C = arb(2)**arb(0.25)*(2/arb(m))**arb(-0.25)*mult*abs(c)*g.exp()/(m*corr)
        terms.append((C, arb(1.75), PI*3/4 - g*2/m, g*2*(2/arb(m)).sqrt()))
    C = arb(2)**arb(0.25)*(2/arb(m))**arb(-0.25)*T/(m*corr)
    terms.append((C, arb(1.75), 3*PI/4, arb(0)))
    total = arb(0); neg = True
    for (C, p, al, be) in terms:
        total += C*t**p*(-al*t + be*t.sqrt()).exp()
        der = p/t - al + be/(2*t.sqrt())
        if not (der < 0): neg = False
        if not (al > 0): neg = False
    return total, neg
if __name__ == "__main__":
    t0 = time.time(); ALL = True
    for m in LEVELS:
        Pol = polar_data(m); T, B = Tbound(m, Pol)
        # (A) exact coefficients
        nmax = (N0[m] + m*m)//(4*m) + 2
        ctx, phi, _ = build(m, nmax)
        # the integral polynomial has the extremal polar part, so it is the extremal genus (Lemma g4:lem:unique)
        Wm = W_ext(ctx, m)
        polar_ok = all(phi.coeff(n, l) == Wm.coeff(n, l) for l in range(1, m+1) for n in range(0, nmax+1) if 4*m*n - l*l < 0)
        assert polar_ok
        c00 = phi.coeff(0, 0); assert c00 == 12*m - 2
        bad = []; cnt = 0; Dmax_checked = 0
        for n in range(1, nmax+1):
            for l in range(-m*ctx.K, m*ctx.K+1):
                D = 4*m*n - l*l
                if D > 0:
                    c = phi.coeff(n, l); cnt += 1
                    if not ((-1)**(l % 2)*c > 0): bad.append((n, l, c))
        # every class and every D < N0 has a representative with n <= nmax:
        assert all((D + mu*mu) % (4*m) != 0 or (D + mu*mu)//(4*m) <= nmax for mu in range(0, m+1) for D in range(1, N0[m]))
        okA = not bad
        # (B) subintervals of [sqrt(N0), TBIG]
        ta = math.sqrt(N0[m]); worst = 0.0; nint = 0; okB = True
        while ta < float(TBIG.mid()):
            tb = min(ta*(1+1e-3), float(TBIG.mid()))
            r = interval_ratio(m, ta, tb, Pol, T); nint += 1
            if not (r < 1): okB = False; print("  interval fails", m, ta, tb, r); break
            worst = max(worst, float(r.upper()))
            ta = tb
        # (C) tail
        tot, neg = tail_ok(m, Pol, T, TBIG)
        okC = bool(tot < 1) and neg
        ALL &= okA and okB and okC
        print("m=%2d  N0=%d  polar terms=%d  max|phi| at Im tau=1/2 <= %s  T <= %s" % (m, N0[m], len(Pol), B.str(4, radius=False), T.str(4, radius=False)))
        print("      (A0) polar part of the integral polynomial = extremal polar polynomial: True; c(0,0) = %d" % c00)
        print("      (A) %d coefficients with n <= %d, D > 0 checked exactly: signs %s" % (cnt, nmax, "OK" if okA else bad[:5]))
        print("      (B) %d subintervals of [sqrt(N0), %s]: max envelope ratio %.3e  -> %s" % (nint, TBIG.str(3, radius=False), worst, okB))
        print("      (C) tail t >= %s: envelope sum %s, all log-derivatives negative: %s" % (TBIG.str(3, radius=False), tot.str(3, radius=False), neg), flush=True)
    print("CONJECTURE g4:conj:sign HOLDS FOR ALL NINE LEVELS:", ALL, " time %.0f s" % (time.time()-t0))
