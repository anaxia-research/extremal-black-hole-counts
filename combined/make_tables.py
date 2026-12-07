"""Exact values tables (LaTeX) for the appendix: p_k(n), N_k(j), beta_k, R_k(n).  Run: python3 make_tables.py > tables.tex"""
import math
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
LJ = 120
s3 = [0]*(LJ+3)
for d in range(1, LJ+3):
    for m in range(d, LJ+3, d): s3[m] += d**3
E4 = [1]+[240*s3[n] for n in range(1, LJ+3)]
eu = euler(LJ+2); e3 = mul(mul(eu, eu, LJ+3), eu, LJ+3); e6 = mul(e3, e3, LJ+3); e12 = mul(e6, e6, LJ+3); P24 = mul(e12, e12, LJ+3)
inv = [0]*(LJ+3); inv[0] = 1
for i in range(1, LJ+3): inv[i] = -sum(P24[j]*inv[i-j] for j in range(1, i+1))
jq = mul(mul(mul(E4, E4, LJ+3), E4, LJ+3), inv, LJ+3)
cJ = {i-1: jq[i] for i in range(LJ+3)}; cJ[0] -= 744
p2 = [1]+[0]*200
for part in range(2, 201):
    for i in range(part, 201): p2[i] += p2[i-part]
def wB(k, n):
    if n <= 0: return p2[k+n]
    return sum(p2[k-m]*(m//a)*cJ[m*n//(a*a)] for m in range(1, k+1) for a in range(1, m+1) if m % a == 0 and n % a == 0)
EP = {}
k = 0
while True:
    done = True
    for kk in ([k, -k] if k else [0]):
        j = kk*(3*kk-1)//2
        if j <= 10: EP[j] = (-1)**abs(kk); done = False
    if done and k > 0: break
    k += 1
def pk(k, n):
    u = [0]+[wB(k, t)-p2[k+t] for t in range(1, n+1)]
    return sum(s*u[n-j] for j, s in EP.items() if j < n)
KN = 200
A = [0]*(KN+2); A[0] = 1
for n in range(1, KN+2):
    e = 2*n-1
    if e > KN+1: break
    for _ in range(24):
        for i in range(KN+1, e-1, -1): A[i] += A[i-e]
kappa = [0]+[A[N+1] for N in range(1, KN+1)]
dd = [1]+[0]*200
for n in range(1, 201):
    e = 2*n+1
    if e <= 200:
        for i in range(200, e-1, -1): dd[i] += dd[i-e]
    e = 2*n+2
    if e <= 200:
        for i in range(e, 201): dd[i] += dd[i-e]
def eps_a(a, N):
    if a % 2 == 1: return kappa[N]
    if a % 4 == 2: return (-1)**(N+1)*kappa[N]
    return cJ[N]
def kappa_m(m, n): return sum((m//a)*eps_a(a, m*n//(a*a)) for a in range(1, m+1) if m % a == 0 and n % a == 0)
def wN(k, j): return dd[k+j] if j <= 0 else sum(dd[k-m]*kappa_m(m, j) for m in range(1, k+1))
def Nk(k, j):
    u = [0]+[wN(k, t)-dd[k+t] for t in range(1, j+1)]
    tri = [(i*(i+1)//2, -1 if i % 4 in (1, 2) else 1) for i in range(6)]
    return sum(s*u[j-t] for t, s in tri if t < j)
Lam = [0]*101; Lam[0] = 1
for n in range(1, 101):
    mo = 2*n-1
    if mo > 100: break
    r = 1
    while r*mo <= 100:
        Lam[r*mo] -= 24*mo*(-1)**(r-1); r += 1
beta = [(-1)**k*sum(dd[i]*Lam[k-i] for i in range(k+1)) for k in range(30)]
def series_E(r, L):
    so = [0]*(L+1)
    for d in range(1, L+1, 2):
        for m in range(d, L+1, d): so[m] += d
    Ls = mul([1]+[24*so[i] for i in range(1, L+1)], [1, 1]+[0]*(L-1), L+1)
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
ES = {r: series_E(r, 12) for r in range(1, 13)}; RS = {r: series_rho(r, 5) for r in range(1, 6)}
def Rk(k, n):
    m = math.isqrt(n); v = (-1)**m*beta[k] if m*m == n else 0
    return v+sum(4096**r*RS[r][n-r]*ES[r][k-r] for r in range(1, min(k, n)+1))//2
out = []
out.append(r"""\begin{table}[ht]
\centering
\scriptsize
\begin{tabular}{@{}rrr@{\qquad}rrr@{}}
\toprule
$k$ & $n$ & $p_k(n)$ & $k$ & $n$ & $p_k(n)$\\
\midrule""")
for blk in [(1, 4), (2, 5), (3, 6)]:
    for n in range(1, 6):
        out.append("%d&%d&%d & %d&%d&%d\\\\" % (blk[0], n, pk(blk[0], n), blk[1], n, pk(blk[1], n)))
    out.append("\\midrule" if blk[0] < 3 else "\\bottomrule")
out.append(r"""\end{tabular}
\caption{Exact numbers $p_k(n)$ of Virasoro primaries of weight $k+n$ in $Z_k$.}\label{tab:exactbos}
\end{table}
""")
out.append(r"""\begin{table}[ht]
\centering
\scriptsize
\begin{tabular}{@{}rrrrrr@{}}
\toprule
$k$ & $N_k(1)$ & $N_k(2)$ & $N_k(3)$ & $N_k(4)$ & $N_k(5)$\\
\midrule""")
for k in range(1, 9):
    out.append("%d & %s\\\\" % (k, " & ".join(str(Nk(k, j)) for j in range(1, 6))))
out.append(r"""\bottomrule
\end{tabular}
\caption{The numbers $N_k(j)$ of $\mathcal N=1$ superconformal primaries of weight $\frac{k+j}2$ in the extremal NS function of central charge $12k$.}\label{tab:exactns}
\end{table}
""")
out.append(r"""\begin{table}[ht]
\centering
\scriptsize
\begin{tabular}{@{}rrrrr@{}}
\toprule
$k$ & $\beta_k$ & $R_k(1)$ & $R_k(2)$ & $R_k(3)$\\
\midrule""")
for k in range(1, 13):
    out.append("%d & %d & %d & %d & %d\\\\" % (k, beta[k], Rk(k, 1), Rk(k, 2), Rk(k, 3)))
out.append(r"""\bottomrule
\end{tabular}
\caption{Witten's Ramond index $\beta_k$ and the numbers $R_k(n)$ of Ramond primary multiplets of weight $\frac k2+n$. The values of $\beta_k$ for $k\le10$ agree with \cite[Table~1]{Wit07}.}\label{tab:exactr}
\end{table}
""")
out.append("% beta_k for k <= 24: " + ", ".join(str(beta[k]) for k in range(1, 25)))
print("\n".join(out))
