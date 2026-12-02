"""Independent bivariate-bicycle (BB) qLDPC code checker: own GF(2) linear algebra on python-int bitsets. No bare asserts."""
import sys, json, itertools, random
def need(c, m):
    if not c: raise RuntimeError('BBCHECK_FAIL: ' + m)
def mono(l, m, a, b):
    # rows of the permutation matrix x^a y^b on Z_l x Z_m, as list of column index per row
    return [((i + a) % l) * m + ((j + b) % m) for i in range(l) for j in range(m)]
def mat(l, m, terms):
    n = l * m; rows = [0] * n
    for a, b in terms:
        for r, c in enumerate(mono(l, m, a, b)): rows[r] ^= (1 << c)
    return rows
def transpose(rows, ncols):
    out = [0] * ncols
    for r, v in enumerate(rows):
        c = 0
        while v:
            if v & 1: out[c] |= (1 << r)
            v >>= 1; c += 1
    return out
def build(l, m, A, B):
    n = l * m; Am = mat(l, m, A); Bm = mat(l, m, B)
    AT = transpose(Am, n); BT = transpose(Bm, n)
    HX = [Am[r] | (Bm[r] << n) for r in range(n)]
    HZ = [BT[r] | (AT[r] << n) for r in range(n)]
    return HX, HZ, 2 * n
def rref(rows):
    piv = {}; 
    for v in rows:
        for p, r in piv.items():
            if (v >> p) & 1: v ^= r
        if v:
            p = v.bit_length() - 1
            for q in list(piv):
                if (piv[q] >> p) & 1: piv[q] ^= v
            piv[p] = v
    return piv
def rank(rows): return len(rref(rows))
def nullspace(rows, n):
    # basis of {v: <row,v>=0 for all rows} via rref on rows
    piv = rref(rows); pivcols = set(piv); basis = []
    for f in range(n):
        if f in pivcols: continue
        v = 1 << f
        for p, r in piv.items():
            if (r >> f) & 1: v |= (1 << p)
        basis.append(v)
    return basis
def par(x): return bin(x).count('1') & 1
def in_span(piv, v):
    for p, r in piv.items():
        if (v >> p) & 1: v ^= r
    return v == 0
def logicals(Hc, Hother, n):
    """Representatives of ker(Hc)/rowspace(Hother)."""
    ker = nullspace(Hc, n); piv = rref(Hother); out = []
    for v in ker:
        w = v
        for p, r in piv.items():
            if (w >> p) & 1: w ^= r
        if w:
            piv[w.bit_length() - 1] = w; 
            piv = rref(list(piv.values())); out.append(v)
    return out
def analyze(l, m, A, B):
    HX, HZ, n = build(l, m, A, B)
    comm = all(par(x & z) == 0 for x in HX for z in HZ)
    need(comm, 'CSS commutation')
    rx, rz = rank(HX), rank(HZ); k = n - rx - rz
    return dict(n=n, rankHX=rx, rankHZ=rz, k=k, css_commute=comm, HX=HX, HZ=HZ)
def cnf_logical(Hc, L, n, maxwt, units=()):
    """Own encoding: v in ker(Hc) (parity via chained XOR vars), some L-row anticommutes (y_r), weight<=maxwt (totalizer-free: sequential counter, own indexing)."""
    cl = []; nv = [n]
    def new(): nv[0] += 1; return nv[0]
    def xor_zero(cols, extra=None):
        # chain: t1 = c0^c1; t2 = t1^c2 ... final == 0 (or == extra var)
        lits = [c + 1 for c in cols]
        if extra is not None: lits = lits + [extra]
        acc = lits[0]
        for x in lits[1:]:
            t = new()
            cl.extend([[-acc, -x, -t], [acc, x, -t], [acc, -x, t], [-acc, x, t]]); acc = t
        return acc
    for row in Hc:
        cols = [c for c in range(n) if (row >> c) & 1]
        a = xor_zero(cols); cl.append([-a])
    ys = []
    for row in L:
        cols = [c for c in range(n) if (row >> c) & 1]
        y = xor_zero(cols); ys.append(y)
    cl.append(ys)
    # sequential counter: cnt[i][j] true if >= j of first i vars set
    K = maxwt
    cnt = [[None] * (K + 2) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, min(i, K + 1) + 1): cnt[i][j] = new()
    for i in range(1, n + 1):
        x = i
        # x_i alone gives count>=1
        cl.append([-x, cnt[i][1]])
        if i > 1:
            for j in range(1, min(i - 1, K + 1) + 1): cl.append([-cnt[i - 1][j], cnt[i][j]])
            for j in range(2, min(i, K + 1) + 1): cl.append([-x, -cnt[i - 1][j - 1], cnt[i][j]])
    cl.append([-cnt[n][K + 1]])
    for u in units: cl.append([u])
    return nv[0], cl
def write_cnf(path, nv, cl):
    with open(path, 'w') as f:
        f.write('p cnf %d %d\n' % (nv, len(cl)))
        for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
