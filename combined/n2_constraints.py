"""N=2 extremal elliptic genera: the three necessary conditions (Theorems on odd levels,
m = 2 mod 4 and m = 0 mod 4), computed exactly for all m <= MMAX.
Needs python-flint (fmpz_series).  Run: python3 n2_constraints.py [MMAX]"""
import sys, math, time
MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
t0 = time.time()
# ---------- odd levels: 2C(N) - (-1)^((m-1)/2) r(N) = 3m-1, N = 2m-1 ----------
def C(N):
    cnt = 0; u = 1
    while u*u <= N:
        cnt += 2*(2*math.isqrt((N-u*u)//4)+1); u += 2
    return cnt
def rho_r(N):
    rho = 0; r = 0; u = 1
    while u*u <= N:
        rem = N-u*u
        if rem % 4 == 0:
            b = math.isqrt(rem//4)
            if b*b == rem//4:
                mult = 2 if b == 0 else 4     # (+-u, +-b)
                rho += mult; r += mult*(-1)**b
        u += 2
    return rho, r
odd_sol = []
for m in range(1, MMAX+2, 2):
    N = 2*m-1
    c = C(N); rho, r = rho_r(N)
    lhs = 2*c-(-1)**((m-1)//2)*r
    assert lhs == 2*c-rho                      # the two forms of the lattice identity
    assert lhs >= math.pi/2*N-6*math.sqrt(N)-4
    if lhs == 3*m-1: odd_sol.append(m)
print("odd m <= %d with 2C - rho = 3m-1:" % (MMAX+1), odd_sol)
# ---------- power series in s up to s^L (flint fmpz_series) ----------
from flint import fmpz_series, ctx
L = MMAX//2 + 1
ctx.cap = L+1
def S(coeffs): return fmpz_series(coeffs)
# Euler: prod_{n>=1} (1-x^n) = sum_k (-1)^k x^{k(3k-1)/2}; here x = s^2
eul = [0]*(L+1); k = 0
while True:
    done = True
    for kk in ([k, -k] if k else [0]):
        e = 2*(kk*(3*kk-1)//2)
        if e <= L: eul[e] += (-1)**abs(kk); done = False
    if done and k > 0: break
    k += 1
E = S(eul)
P3inv = 1/(E*E*E)                       # prod (1-q^n)^{-3}
t3 = [0]*(L+1); t4 = [0]*(L+1); t2h = [0]*(L+1)
n = 0
while n*n <= L:
    t3[n*n] += 1 if n == 0 else 2; t4[n*n] += 1 if n == 0 else 2*(-1)**n; n += 1
n = 0
while n*(n+1) <= L:
    t2h[n*(n+1)] += 2; n += 1
T3 = S(t3); T4 = S(t4); T2h = S(t2h)
G = T3*P3inv                            # G = theta3 / prod(1-q^n)^3
# check the product formula of G on the first terms
chk = [0]*201; chk[0] = 1
for e in [2*n-1 for n in range(1, 101) for _ in range(2)]+[4*n for n in range(1, 51) for _ in range(2)]:
    for i in range(e, 201): chk[i] += chk[i-e]
assert all(int(G.coeffs()[i]) == chk[i] for i in range(201))
T2_4 = S([0]+[0]*0) if False else None
T2h4 = T2h**4
T2_4 = S([0]+[int(c) for c in T2h4.coeffs()][:L])
T = T4**4 - T2_4
rat = S([1]+[2*(-1)**k for k in range(1, L+1)])          # (1-s)/(1+s)
LGc = (rat*G*T).coeffs()
dT3 = S([i*t3[i] for i in range(L+1)])                   # s d/ds theta3 = 2 q d/dq theta3
twoR2c = (rat*dT3*P3inv).coeffs()
cub = S([(-1)**k*(k+1)*(k+2)//2 for k in range(L+1)])     # 1/(1+s)^3
R1c = (S([0, 2, -2])*cub*G).coeffs()
LG = lambda i: int(LGc[i]) if i < len(LGc) else 0
two_fail = []; zero_sol = []; Ltab = {}; Xtab = {}
for m in range(2, MMAX+1, 4):
    N = m//2; Lm = LG(N); Ltab[m] = Lm
    if m == 2: assert Lm == -24
    elif not Lm < -12*m: two_fail.append(m)
for m in range(4, MMAX+1, 4):
    N = m//2
    R2 = int(twoR2c[N]); assert R2 % 2 == 0; R2 //= 2
    R1 = int(R1c[N])
    X = -(4*m-2)*R2-R1-2*m*m; Xtab[m] = (R1, R2, X)
    if X == 0: zero_sol.append(m)
    elif X > 0: print("X>0 at", m)
print("m = 2 mod 4, m <= %d: L(2) = -24, failures of L(m) < -12m for m >= 6:" % MMAX, two_fail)
print("m = 0 mod 4, m <= %d: X(m) = 0 exactly for" % MMAX, zero_sol, "; X(m) < 0 otherwise")
defect = {}
for m in range(1, 41, 2):
    N = 2*m-1; c = C(N); rho, r = rho_r(N); defect[m] = 2*c-rho-(3*m-1)
print("odd defect 2C(2m-1)-rho(2m-1)-(3m-1) for odd m <= 39:", [(m, defect[m]) for m in defect])
print("first odd m with positive defect:", [m for m in defect if defect[m] > 0][:3])
if MMAX >= 398: print("log10|L(398)| = %.2f; L(6)+72 = %d" % (math.log10(abs(Ltab[398])), Ltab[6]+72))
print("table m=2 mod 4:", [(m, Ltab[m]) for m in range(2, 63, 4)])
print("table m=0 mod 4:", [(m,)+Xtab[m] for m in range(4, 57, 4)])
# figure: the constraint for m = 2 mod 4
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'axes.linewidth': 0.6, 'lines.linewidth': 1.1,
                     'grid.color': '0.85', 'grid.linewidth': 0.5, 'legend.frameon': False, 'mathtext.fontset': 'cm'})

FIGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs"); os.makedirs(FIGS, exist_ok=True)
ms2 = [m for m in range(6, 401, 4)]
fig, ax = plt.subplots(figsize=(5.2, 3.0))
ax.plot(ms2, [math.log10(abs(Ltab[m])) for m in ms2], 'o', mfc='white', mec='k', ms=2.5, label=r'$\log_{10}|L(m)|$')
ax.plot(ms2, [math.log10(12*m) for m in ms2], 'k-', lw=1.0, label=r'$\log_{10}(12m)$')
ax.set_xlabel(r'$m\equiv 2$ (mod 4)'); ax.set_xlim(0, 400); ax.grid(True); ax.legend(loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(FIGS, "two_constraint.pdf")); plt.close(fig)
print("time %.1f s" % (time.time()-t0))
