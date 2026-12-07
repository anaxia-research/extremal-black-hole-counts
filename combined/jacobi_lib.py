"""Exact weak Jacobi forms via Kronecker substitution (python-flint fmpz_poly / fmpq_poly).
A form of index m (integral), truncated at q^NQ, is stored as fmpz_poly in t with
q^n y^l  ->  t^(n*W + l + m*K),  K = 1 + 2*ceil(sqrt(NQ)),  W = 2*MMAX*K + 1.
For a weak Jacobi form of index m, |l| <= sqrt(4mn+m^2) <= m*K, so there is no overlap."""
import flint, math
class Ctx:
    def __init__(self, NQ, MMAX):
        self.NQ = NQ; self.K = 1 + 2*math.isqrt(NQ) + 2; self.MMAX = MMAX
        self.OFF = MMAX*self.K + 3*NQ + 4; self.W = 2*self.OFF + 1
        self.L = (NQ+1)*self.W
    def tr(self, p): return flint.fmpz_poly(p.coeffs()[:self.L])
    def mono(self, n, l, m, c=1):
        e = n*self.W + l + m*self.K
        return flint.fmpz_poly([0]*e + [c])
class JF:
    def __init__(self, ctx, poly, m, den=1):
        self.c = ctx; self.p = poly; self.m = m; self.den = den
    def __mul__(self, o):
        if isinstance(o, int): return JF(self.c, self.p*o, self.m, self.den)
        assert self.m + o.m <= self.c.MMAX
        return JF(self.c, self.c.tr(self.p*o.p), self.m+o.m, self.den*o.den)
    __rmul__ = __mul__
    def __add__(self, o):
        assert self.m == o.m and self.den == o.den
        return JF(self.c, self.p+o.p, self.m, self.den)
    def __sub__(self, o): return self + (-1)*o
    def __pow__(self, e):
        r = one(self.c)
        for _ in range(e): r = r*self
        return r
    def coeff(self, n, l):
        e = n*self.c.W + l + self.m*self.c.K
        cs = self.p.coeffs()
        v = int(cs[e]) if 0 <= e < len(cs) else 0
        assert v % self.den == 0
        return v//self.den
    def row(self, n):
        return {l: self.coeff(n, l) for l in range(-self.m*self.c.K, self.m*self.c.K+1) if self.coeff(n, l)}
def one(ctx): return JF(ctx, ctx.mono(0, 0, 0), 0)
def qseries(ctx, coeffs):  # index 0 series sum c_n q^n
    W = ctx.W; out = [0]*((ctx.NQ)*W+1)
    for n, c in enumerate(coeffs[:ctx.NQ+1]): out[n*W] = c
    return JF(ctx, flint.fmpz_poly(out), 0)
def sigma(k, n): return sum(d**k for d in range(1, n+1) if n % d == 0)
def E4(ctx): return qseries(ctx, [1]+[240*sigma(3, n) for n in range(1, ctx.NQ+1)])
def E6(ctx): return qseries(ctx, [1]+[-504*sigma(5, n) for n in range(1, ctx.NQ+1)])
def _ymono(ctx, l):  # y^l as index-0 object; allowed only inside products that end with the right index
    return flint.fmpz_poly([0]*(l+0) + [1]) if l >= 0 else None
def raw_series(ctx, terms, m):
    """terms: dict (n,l)->c, as an index-m object"""
    W = ctx.W; L = ctx.L; out = {}
    for (n, l), c in terms.items():
        if n <= ctx.NQ: out[n*W + l + m*ctx.K] = out.get(n*W + l + m*ctx.K, 0) + c
    mx = max(out) if out else 0
    arr = [0]*(mx+1)
    for e, c in out.items(): arr[e] = c
    return JF(ctx, flint.fmpz_poly(arr), m)
def _prod_factor(ctx, n, a, e, m0=0):
    """(1 - q^n y^a)^e as an index-0 object if e>0; geometric series if e<0 (truncated)."""
    W = ctx.W
    if e > 0:
        p = flint.fmpz_poly([1])
        f = {}
        for j in range(e+1):
            if n*j <= ctx.NQ:
                f[(n*j, a*j)] = math.comb(e, j)*(-1)**j
        return f
    else:
        f = {}; e = -e
        # (1-x)^(-e) = sum_j C(j+e-1, e-1) x^j
        j = 0
        while n*j <= ctx.NQ:
            f[(n*j, a*j)] = math.comb(j+e-1, e-1); j += 1
        return f
def product_form(ctx, prefactor, factors, m):
    """prefactor: dict (0,l)->c ; factors: list of (n, a, e) meaning (1-q^n y^a)^e, |a|<=3; result index m.
    Partial products are kept with the large offset ctx.OFF (|y-degree| <= 3*NQ + 1 at every stage),
    and shifted to the offset m*K at the end, where the bound |l| <= m*K of a weak Jacobi form applies."""
    W = ctx.W; OFF = ctx.OFF
    arr = {}
    for (n, l), c in prefactor.items(): arr[n*W + l + OFF] = c
    A = [0]*(max(arr)+1)
    for k_, c in arr.items(): A[k_] = c
    res = flint.fmpz_poly(A)
    for (n, a, e) in factors:
        f = _prod_factor(ctx, n, a, e)
        arr = {}
        for (nn, ll), c in f.items():
            assert abs(ll) <= 3*ctx.NQ
            arr[nn*W + ll + OFF] = c
        A = [0]*(max(arr)+1)
        for k_, c in arr.items(): A[k_] = c
        cs = (res*flint.fmpz_poly(A)).coeffs()[OFF:ctx.L+OFF]
        res = flint.fmpz_poly(cs)
    # check the window and shift offset OFF -> m*K
    cs = [int(c) for c in res.coeffs()]
    out = [0]*ctx.L
    for e, c in enumerate(cs):
        if c:
            n, r = divmod(e, W); l = r - OFF
            assert abs(l) <= m*ctx.K, (n, l)
            out[n*W + l + m*ctx.K] = c
    return JF(ctx, ctx.tr(flint.fmpz_poly(out)), m)
def phi_m21(ctx):
    fac = []
    for n in range(1, ctx.NQ+1):
        fac += [(n, 1, 2), (n, -1, 2), (n, 0, -4)]
    return product_form(ctx, {(0, 1): 1, (0, 0): -2, (0, -1): 1}, fac, 1)
def phi_01(ctx):
    pm2 = phi_m21(ctx)
    fac = []
    for n in range(1, ctx.NQ+1):
        fac += [(n, 1, 2), (n, -1, 2), (n, 0, -4)]
    F = product_form(ctx, {(0, 0): 1}, fac, 1)          # index-1 bookkeeping (it is part of phi_{0,1})
    P = {}
    for n in range(1, ctx.NQ+1):
        for d in range(1, n+1):
            if n % d == 0:
                P[(n, d)] = P.get((n, d), 0)+d; P[(n, -d)] = P.get((n, -d), 0)+d; P[(n, 0)] = P.get((n, 0), 0)-2*d
    Pf = raw_series(ctx, P, 0)
    return pm2 + 12*F + 12*(pm2*Pf)
def phi_03(ctx):
    fac = []
    for n in range(1, ctx.NQ+1):
        fac += [(n, 2, 2), (n, -2, 2), (n, 1, -2), (n, -1, -2)]
    return product_form(ctx, {(0, 1): 1, (0, 0): 2, (0, -1): 1}, fac, 3)
def phi_04(ctx):
    fac = []
    for n in range(1, ctx.NQ+1):
        fac += [(n, 3, 1), (n, -3, 1), (n, 1, -1), (n, -1, -1)]
    return product_form(ctx, {(0, 1): 1, (0, 0): 1, (0, -1): 1}, fac, 4)
def phi_02(ctx, p01=None, pm2=None, e4=None):
    p01 = p01 or phi_01(ctx); pm2 = pm2 or phi_m21(ctx); e4 = e4 or E4(ctx)
    num = p01*p01 - e4*(pm2*pm2)
    cs = [int(c) for c in num.p.coeffs()]
    assert all(c % 24 == 0 for c in cs), "phi_{0,2} not integral?"
    return JF(ctx, flint.fmpz_poly([c//24 for c in cs]), 2)
def W_ext(ctx, m):
    """W_m = (1-q) y^m prod (1-y q^{n+1})(1-y^{-1} q^n)/(1-q^n)^2"""
    fac = [(1, 0, 1)]
    for n in range(1, ctx.NQ+1):
        fac += [(n+1, 1, 1), (n, -1, 1), (n, 0, -2)]
    return product_form(ctx, {(0, m): 1}, fac, m)
