"""Recompute AE1.2 dual X/Z block statistics from counts: own Wilson 95%, disjointness, exact conditional binomial two-sided p (equal-shots two-proportion test)."""
import json, math
import os; D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'c29', 'dual_xz_50k_counts.json')))
R = D['block_counts']; N = 50000
def wil(k, n, z=1.959963984540054):
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)); return ((c - h) / d, (c + h) / d)
def binom2(a, b):  # two-sided exact test of a ~ Bin(a+b, 1/2)
    m = a + b
    if m == 0: return 1.0
    pr = [math.comb(m, i) / 2 ** m for i in range(m + 1)]; pa = pr[a]
    return min(1.0, sum(x for x in pr if x <= pa * (1 + 1e-12)))
out = {}; bad = 0
for code, bs in R.items():
    for basis, pts in bs.items():
        if basis not in ('X', 'Z'): continue
        for p, r in pts.items():
            if r.get('n_shots', N) != N: print('shots', code, basis, p, r.get('n_shots'))
            w = wil(r['block_fails'], N); ok = all(abs(a - b) < 1e-12 for a, b in zip(w, r['p_block_ci95'])); bad += not ok
            out[(code, basis, p)] = (r['block_fails'], w)
print('wilson_mismatches', bad)
for basis in 'XZ':
    for p in ('0.0015', '0.0020'):
        ki, wi = out[('IBM-Gross-144-12-12-w6', basis, p)]
        for c in ('Symons-144-14-14-w8', 'AGY-BB-192-24-12-w8'):
            k, w = out[(c, basis, p)]
            print(f'{basis} p={p} {c}: {k} vs IBM {ki}  disjoint={w[0] > wi[1]}  exact_p={binom2(k, ki):.2e}')
for c in ('IBM-Gross-144-12-12-w6', 'Symons-144-14-14-w8', 'AGY-BB-192-24-12-w8'):
    for p in ('0.0015', '0.0020'):
        kx, wx = out[(c, 'X', p)]; kz, wz = out[(c, 'Z', p)]
        print(f'X-vs-Z {c} p={p}: X {kx} Z {kz}  CI_overlap={not (wx[0] > wz[1] or wz[0] > wx[1])}  exact_p={binom2(kx, kz):.3f}')
