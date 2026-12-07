# Search for a counterexample to part 1 of g3:conj:2adic at k=2:
# v2(h_n(2)) >= v2(h_n(1)) fails iff v2(b1(n-1)) >= 13 + v2(b2(n-2)), where
# h_n(1) = 4096 b1(n-1), h_n(2) = 4096*48*b1(n-1) + 4096^2*b2(n-2).
# Computation modulo 2^63 (valuations below 63 are exact).
import flint, sys, time
N = int(sys.argv[1]); MOD = 2**63
t0 = time.time()
def pent(N, step):
    c = [0]*N; k = 0
    while True:
        done = True
        for kk in ([0] if k == 0 else [k, -k]):
            e = step*(kk*(3*kk-1)//2)
            if e < N: c[e] = (c[e] + (1 if kk % 2 == 0 else -1)) % MOD; done = False
        if done and k > 0: break
        k += 1
    return flint.nmod_poly(c, MOD)
P1 = pent(N, 1); P2 = pent(N, 2)
D = P2.mul_low(P1.inverse_series_trunc(N), N); del P1, P2
B1 = D.pow_trunc(24, N); del D
B2 = B1.mul_low(B1, N)
print("series done", round(time.time()-t0,1), flush=True)
b1 = B1.coeffs(); b2 = B2.coeffs()
def v2(a):
    a = int(a)
    if a == 0: return 63
    return (a & -a).bit_length()-1
found = []; maxv = 0; best = None
for n in range(3, N):
    x = int(b1[n-1])
    if x & 0x1FFF: continue            # v2(b1) <= 12: no violation possible since v2(b2)>=... (need v1 >= 13)
    v1 = v2(x); w = v2(b2[n-2])
    if v1 >= 13 + w:
        h1 = 4096*x; h2 = 4096*48*x + 4096**2*int(b2[n-2])
        found.append((n, v1, w, v2(h1), v2(h2 % MOD)))
    if n % 2 and v1 - w > maxv: maxv = v1 - w; best = (n, v1, w)
print("N =", N, "time", round(time.time()-t0,1))
print("largest v2(b1)-v2(b2) over odd n:", maxv, best)
print("counterexamples (n, v2 b1, v2 b2, v2 h_n(1), v2 h_n(2)):", found[:20], len(found))
