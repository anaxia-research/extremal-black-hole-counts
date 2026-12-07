"""Exact finite range for the bosonic extremal partition functions Z_k:
Virasoro primary counts p_k(n) for k <= KMAX, n <= NMAX from the Hecke formula and the pentagonal
expansion, with an independent check of Z_k by elimination of its polar part with powers of J.
Run: python3 bosonic_finite.py [KMAX NMAX]"""
import sys, time
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 200
t0 = time.time()
L = KMAX*NMAX+2
s3 = [0]*(L+3)
for d in range(1, L+3):
    for m in range(d, L+3, d): s3[m] += d**3
E4 = [1]+[240*s3[n] for n in range(1, L+3)]
def mul(a, b, n):
    c = [0]*n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n-i]):
                if y: c[i+j] += x*y
    return c
P = [1]+[0]*(L+2)            # prod (1-q^n)^24 via Euler pentagonal cubed? use direct 24 multiplications by (1-q^n) truncated
eul = [0]*(L+3); k = 0
while True:
    done = True
    for kk in ([k, -k] if k else [0]):
        e = kk*(3*kk-1)//2
        if e <= L+2: eul[e] += (-1)**abs(kk); done = False
    if done and k > 0: break
    k += 1
e3 = mul(mul(eul, eul, L+3), eul, L+3)
e6 = mul(e3, e3, L+3); e12 = mul(e6, e6, L+3); P = mul(e12, e12, L+3)
inv = [0]*(L+3); inv[0] = 1
for i in range(1, L+3): inv[i] = -sum(P[j]*inv[i-j] for j in range(1, i+1))
jq = mul(mul(mul(E4, E4, L+3), E4, L+3), inv, L+3)
c = {i-1: jq[i] for i in range(L+3)}; c[0] -= 744
assert c[1] == 196884 and c[2] == 21493760 and c[3] == 864299970
p2 = [1]+[0]*(L+KMAX+2)
for part in range(2, L+KMAX+3):
    for i in range(part, L+KMAX+3): p2[i] += p2[i-part]
def w(k, n):
    if n <= 0: return p2[k+n]
    return sum(p2[k-m]*(m//a)*c[m*n//(a*a)] for m in range(1, k+1) for a in range(1, m+1) if m % a == 0 and n % a == 0)
epsj = {}
k = 0
while True:
    done = True
    for kk in ([k, -k] if k else [0]):
        j = kk*(3*kk-1)//2
        if j <= NMAX: epsj[j] = (-1)**abs(kk); done = False
    if done and k > 0: break
    k += 1
pk = {}
for k in range(1, KMAX+1):
    u = [0]+[w(k, t)-p2[k+t] for t in range(1, NMAX+1)]
    pk[k] = [None]+[sum(s*u[n-j] for j, s in epsj.items() if j < n) for n in range(1, NMAX+1)]
nv = KMAX*NMAX
pos = all(pk[k][n] > 0 for k in pk for n in range(1, NMAX+1))
mon_n = all(pk[k][n+1] > pk[k][n] for k in pk for n in range(1, NMAX))
mon_k = all(pk[k+1][n] > pk[k][n] for k in range(1, KMAX) for n in range(1, NMAX+1))
lc = all(pk[k][n]**2 > pk[k][n-1]*pk[k][n+1] for k in pk for n in range(2, NMAX))
print("k <= %d, n <= %d (%d values): positive %s, increasing in n %s, increasing in k %s, strictly log-concave in n %s" % (KMAX, NMAX, nv, pos, mon_n, mon_k, lc))
print("p_1(1), p_1(2), p_4(1) =", pk[1][1], pk[1][2], pk[4][1], " (Witten: 196883, 21296876, 81026609426)")
print("table p_k(1), p_k(2), k<=10:", [(k, pk[k][1], pk[k][2]) for k in range(1, 11)])
# independent check: Z_k from powers of J (polar elimination), k <= 12, n <= 60
NN = 60
Jser = [jq[i]-(744 if i == 1 else 0) for i in range(12*NN+20)]     # index i <-> q^{i-1}
def Jpow(e, n):
    r = [1]+[0]*(n-1)
    for _ in range(e): r = mul(r, Jser, n)
    return r                                         # index i <-> q^{i-e}
for k in range(1, 13):
    n = NN+k+1
    pw = [Jpow(e, n+e) for e in range(k+1)]
    coef = [0]*(k+1); coef[k] = 1
    target = lambda ex: p2[k+ex]
    val = lambda e, ex: pw[e][ex+e] if 0 <= ex+e < len(pw[e]) else 0
    for e in range(k, -1, -1):
        cur = sum(coef[d]*val(d, -e) for d in range(e+1, k+1))
        coef[e] = target(-e)-cur
    for t in range(1, NN+1):
        assert sum(coef[d]*val(d, t) for d in range(k+1)) == w(k, t), (k, t)
print("independent check: for k <= 12 and n <= 60 the coefficients of Z_k obtained by eliminating its polar part with powers of J agree with the Hecke formula")
assert pos and mon_n and mon_k
print("time %.1f s" % (time.time()-t0))
