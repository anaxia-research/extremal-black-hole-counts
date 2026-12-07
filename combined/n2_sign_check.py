# Sanity check of the normalisation: compare exact c_mu(D) with (-1)^mu M(D) and with the full c=1 Rademacher sum.
from n2_sign import *
for m in [1, 5, 13]:
    NQ = 30
    ctx, phi, _ = build(m, NQ)
    Pol = polar_data(m)
    for (l, n) in [(0, 20), (1, 20), (m, 25), (m-1, 22)]:
        D = 4*m*n - l*l
        c = phi.coeff(n, l)
        Dm = arb(D); t = Dm.sqrt()
        M = 2*PI/(2*arb(m)).sqrt()*(arb(m)**2/Dm)**arb(0.75)*Iminus32(PI*t)
        R1 = arb(0)
        for (ll, nn, N, cc) in Pol:
            for nu in ([ll] if ll == m else [ll, -ll]):
                ph = (2*PI*l*nu/(2*m)).cos()       # e(mu nu/2m) + conj from -nu handled by listing both
                R1 += cc/(2*arb(m)).sqrt()*ph*2*PI*(abs(N)/Dm)**arb(0.75)*Iplus32(PI/m*(abs(N)*Dm).sqrt())
        print("m=%2d (n,l)=(%d,%d) D=%d  c=%s  c/((-1)^l M)-1=%s  c/R1-1=%s" % (m, n, l, D, str(c)[:12]+'...',
              (arb(c)/((-1)**l*M)-1).str(3, radius=False), (arb(c)/R1-1).str(3, radius=False)))
