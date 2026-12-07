"""Exact sequences for the log-concavity conjectures (light ranges and small k):
bosonic p_k(n) (Hecke formula + pentagonal sum), N=1 N_k(j) (Faber polynomial of g, times psi),
Ramond R_k(n) (Theorem F(i) through H_k = beta_k + sum_r e_r(k-r) (4096 x B(x))^r)."""
import flint, sys, time, json
t0 = time.time()
flint.ctx.cap = 20
def series_inv(c, N):           # inverse of integer power series with c[0]=1
    return [int(x) for x in (1/flint.fmpz_series(c, prec=N)).coeffs()] + [0]*N
def mul(a, b, N): return ([int(x) for x in (flint.fmpz_poly(a[:N])*flint.fmpz_poly(b[:N])).coeffs()] + [0]*N)[:N]
def eta_prod(N, step=1):        # prod (1-q^{step n}) mod q^N via pentagonal numbers
    c = [0]*N; k = 0
    while True:
        done = True
        for kk in ([0] if k == 0 else [k, -k]):
            e = step*(kk*(3*kk-1)//2)
            if e < N: c[e] += (1 if kk % 2 == 0 else -1); done = False
        if done and k > 0: break
        k += 1
    return c
# ---------------- bosonic
def bosonic(KMAX, NMAX):
    Nc = KMAX*(NMAX+2) + 2
    flint.ctx.cap = Nc + 5
    # J = E4^3/Delta - 744 : c(N), N>=1
    def sig(k, n): return sum(d**k for d in range(1, n+1) if n % d == 0)
    E4 = [1] + [240*sig(3, n) for n in range(1, Nc+2)]
    E43 = mul(mul(E4, E4, Nc+2), E4, Nc+2)
    P = eta_prod(Nc+2); P24 = [int(x) for x in flint.fmpz_poly(P).pow_trunc(24, Nc+2).coeffs()] + [0]*(Nc+2)
    J = mul(E43, series_inv(P24, Nc+2), Nc+2)      # q * J(q) coefficients: index t -> c(t-1)
    c = {t-1: J[t] for t in range(len(J))}; c[0] = 0
    assert c[1] == 196884 and c[2] == 21493760
    # p_2(s): partitions into parts >= 2
    pp = series_inv(eta_prod(KMAX+NMAX+3), KMAX+NMAX+3)
    p2 = [pp[s] - (pp[s-1] if s >= 1 else 0) for s in range(KMAX+NMAX+2)]
    eps = eta_prod(NMAX+2)
    out = {}
    for k in range(1, KMAX+1):
        w = [0]*(NMAX+2)
        for t in range(1, NMAX+2):
            s = 0
            for m in range(1, k+1):
                cm = sum((m//a)*c[m*t//(a*a)] for a in range(1, min(m, t)+1) if m % a == 0 and t % a == 0)
                s += p2[k-m]*cm
            w[t] = s
        u = [0] + [w[t] - p2[k+t] for t in range(1, NMAX+2)]
        out[k] = [None] + [sum(eps[j]*u[n-j] for j in range(0, n)) for n in range(1, NMAX+2)]
    return out
# ---------------- N=1
def ns(KMAX, JMAX):
    N = JMAX + KMAX + 5
    flint.ctx.cap = N + 5
    # g + 24 = q^{-1} prod (1+q^{2n-1})^24 ; store as series in q with shift: G(q) = q*(g+24) = prod(1+q^{2n-1})^24
    A = [1] + [0]*N
    for n in range(1, N//2+2):
        e = 2*n-1
        if e > N: break
        f = [int(x) for x in (flint.fmpz_poly([1]+[0]*(e-1)+[1])**24).coeffs()]
        A = mul(A, f + [0]*N, N+1)
    # D(q) = (1-q) prod (1+q^{2n-1})/(1-q^{2n});  psi(q) = prod (1-q^{2n})/(1+q^{2n-1})
    num = [1] + [0]*N; den = [1] + [0]*N
    for n in range(1, N//2+2):
        e = 2*n-1
        if e <= N: num = mul(num, [1]+[0]*(e-1)+[1] + [0]*N, N+1)
        if 2*n <= N: den = mul(den, [1]+[0]*(2*n-1)+[-1] + [0]*N, N+1)
    Dser = mul(mul([1, -1] + [0]*N, num, N+1), series_inv(den, N+1), N+1)
    psi = mul(den, series_inv(num, N+1), N+1)
    out = {}
    for k in range(1, KMAX+1):
        # Phi_k = polynomial in g with Phi_k = q^{-k} D(q) + O(q). Work with Laurent series offset by k:
        # represent X(q) = q^k * f(q) as a power series.
        L = N + k + 1
        target = [0]*k + Dser[:L]      # q^k * q^{-k} D  -> index shift: coefficient of q^{e} at index e+k
        target = Dser[:L] + [0]*(L - len(Dser[:L]))
        # g = q^{-1}A - 24: q*g = A - 24q
        qg = A[:L] + [0]*(L-len(A[:L])); qg[1] -= 24
        # powers (q g)^e
        pw = [[1] + [0]*(L-1)]
        for e in range(1, k+1): pw.append(mul(pw[-1], qg, L))
        # Phi = sum_e a_e g^e ; q^k Phi = sum_e a_e q^{k-e} (qg)^e
        rem = target[:]     # q^k * (q^{-k} D) = D
        Phi = [0]*L
        for e in range(k, -1, -1):
            a = rem[k-e]      # coefficient of q^{-e}  (index k-e in q^k-scaled series)
            if a:
                for i in range(L - (k-e)):
                    v = a*pw[e][i]
                    Phi[i + k - e] += v; rem[i + k - e] -= v
        assert all(rem[i] == 0 for i in range(0, k+1))   # agrees with q^{-k} D up to O(q)
        # N_k(j) = [q^j](psi * Phi_k), Phi stored as q^k * Phi_k
        prod_ = mul(psi, Phi, L)
        # check the polar part q^{-k} - q^{1-k}
        assert prod_[0] == 1 and prod_[1] == -1 and all(prod_[i] == 0 for i in range(2, k+1)), (k, prod_[:k+2])
        out[k] = [None] + [prod_[j + k] for j in range(1, JMAX+2)]
    return out
# ---------------- Ramond
def ramond(KMAX, NMAX):
    N = max(KMAX, NMAX) + 3
    flint.ctx.cap = N + 5
    P1 = eta_prod(N+1); P2 = eta_prod(N+1, 2)
    Bq = [int(x) for x in flint.fmpz_poly(mul(P2, series_inv(P1, N+1), N+1)).pow_trunc(24, N+1).coeffs()]
    Bq += [0]*(N+1)
    h = [0] + Bq[:N]                       # x B(x)
    u = [4096*v for v in h]
    # Lambda(-p) = 1 + 24 sum sigma_odd(N) p^N ; D(-p) = (1+p) prod (1-p^{2n-1})/(1-p^{2n}); A(-p) = prod (1-p^{2n-1})^24
    def sodd(n): return sum(d for d in range(1, n+1) if n % d == 0 and d % 2)
    Lam = [1] + [24*sodd(n) for n in range(1, N+1)]
    num = [1] + [0]*N; den = [1] + [0]*N
    for n in range(1, N):
        if 2*n-1 <= N: num = mul(num, [1]+[0]*(2*n-2)+[-1]+[0]*N, N+1)
        if 2*n <= N: den = mul(den, [1]+[0]*(2*n-1)+[-1]+[0]*N, N+1)
    Dm = mul(mul([1, 1]+[0]*N, num, N+1), series_inv(den, N+1), N+1)
    beta = mul(Dm, Lam, N+1)               # sum beta_k p^k
    Am = [int(x) for x in flint.fmpz_poly(num).pow_trunc(24, N+1).coeffs()] + [0]*(N+1)
    Aminv = series_inv(Am, N+1)
    E = {}; base = beta[:]
    for r in range(1, KMAX+1):
        base = mul(base, Aminv, N+1); E[r] = base[:]    # E_r = D(-p)Lambda(-p)/A(-p)^r
    upow = [[1]+[0]*N]
    for r in range(1, KMAX+1): upow.append(mul(upow[-1], u, N+1))
    out = {}; outh = {}
    for k in range(1, KMAX+1):
        H = [beta[k]] + [0]*N
        for r in range(1, k+1):
            for n in range(0, N+1): H[n] += E[r][k-r]*upow[r][n]
        # 2R(n) = sum_m (-1)^m h_{n-m^2}
        R = [None]
        for n in range(1, NMAX+1):
            s = 0; m = -int(n**0.5)-1
            for m in range(-int(n**0.5)-1, int(n**0.5)+2):
                if n - m*m >= 0: s += (-1)**(m % 2)*H[n-m*m]
            assert s % 2 == 0
            R.append(s//2)
        out[k] = R; outh[k] = H[:NMAX+1]
    return out, outh, beta
if __name__ == "__main__":
    def lc_ok(seq, a, b):
        return [n for n in range(max(a, 2), b+1) if not (seq[n]**2 > seq[n-1]*seq[n+1])]
    KB = 40
    bos = bosonic(KB, 8*KB+2)
    assert bos[1][1] == 196883 and bos[1][2] == 21296876 and bos[4][1] == 81026609426
    assert bos[10][1] == 229253150061482131
    fails = {k: lc_ok(bos[k], 2, 8*k+1) for k in range(1, KB+1)}
    print("bosonic: p_k(n)^2 > p_k(n-1)p_k(n+1) for k <= %d, 2 <= n <= 8k+1: %s  (%.0f s)" % (KB, all(not v for v in fails.values()), time.time()-t0))
    print("   also n <= 13 for k = 1:", not lc_ok(bos[1], 2, 13))
    KN = 40
    nsd = ns(KN, 20*2+45 if KN < 3 else max(8*KN+2, 46))
    assert nsd[1][1] == 276 and nsd[1][2] == 1771 and nsd[4][1] == 196883 and nsd[10][1] == 389274228
    fails = {k: lc_ok(nsd[k], 2, (20*k+1 if k <= 2 else 8*k+1)) for k in range(1, KN+1)}
    print("N=1: N_k(j)^2 > N_k(j-1)N_k(j+1) for k <= %d, 2 <= j <= (8k+1, or 20k+1 if k<=2): %s  (%.0f s)" % (KN, all(not v for v in fails.values()), time.time()-t0))
    print("   also j <= 44 for k = 1, j <= 30 for k = 3, j <= 36 for k = 4:", not lc_ok(nsd[1], 2, 44), not lc_ok(nsd[3], 2, 30), not lc_ok(nsd[4], 2, 36))
    KR = 60
    ram, ramh, beta = ramond(KR, KR+8)
    assert ram[1][1] == 2024 and ram[1][2] == 45056 and ram[2][1] == 98280 and ram[9][1] == 190580510267
    assert beta[1:11] == [24, 24, 95, 1, 143, 1, 262, -213, 453, -261]
    fails = {k: lc_ok(ram[k], 2, k+1) for k in range(1, KR+1)}
    print("Ramond: R_k(n)^2 > R_k(n-1)R_k(n+1) for k <= %d, 2 <= n <= k+1: %s; small cases n<=7, k<=5: %s  (%.0f s)" % (KR, all(not v for v in fails.values()), all(not lc_ok(ram[k], 2, 7) for k in range(1, 6)), time.time()-t0))
    # evidence for the open parts
    fk = [(k, n) for k in range(2, KR) for n in range(1, KR+8) if not (ram[k][n]**2 > ram[k-1][n]*ram[k+1][n])]
    fh = [(k, n) for k in range(1, KR+1) for n in range(2, KR+7) if not (ramh[k][n]**2 > ramh[k][n-1]*ramh[k][n+1])]
    print("evidence: R_k(n)^2 > R_{k-1}(n)R_{k+1}(n) for 2<=k<%d, 1<=n<%d: %s; h_n^2 > h_{n-1}h_{n+1} for k<=%d, 2<=n<%d: %s" % (KR, KR+8, not fk, KR, KR+7, not fh))
    print("time %.0f s" % (time.time()-t0))
