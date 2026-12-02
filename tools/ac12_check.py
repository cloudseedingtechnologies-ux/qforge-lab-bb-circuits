"""Independent check of AC1.2: own GF(2) code (tools/bbcheck.py), own CNF encoding; needs cadical + drat-trim (env CADICAL, DRAT_TRIM). Writes out/ac12_independent.json. No bare asserts."""
import sys, os, json, subprocess, time
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bbcheck import build, rref, rank, nullspace, logicals, par
CAD = os.environ.get('CADICAL','cadical'); DT = os.environ.get('DRAT_TRIM','drat-trim')
OUT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/out'
CODES = {'AGY144': (12, 6, [(0,0),(2,1),(5,3),(9,4)], [(0,0),(1,2),(3,5),(4,3)]),
         'QEC144': (12, 6, [(0,0),(0,5),(9,1)], [(0,0),(4,2),(5,4),(6,2),(11,5)])}
def need(c, m):
    if not c: raise RuntimeError('FAIL: ' + m)
def supp(v):
    out = []; i = 0
    while v:
        if v & 1: out.append(i)
        v >>= 1; i += 1
    return out
def hist(rows):
    S = [set(supp(r)) for r in rows]; c = Counter()
    for i in range(len(S)):
        for j in range(i + 1, len(S)): c[len(S[i] & S[j])] += 1
    return dict(sorted(c.items()))
class Cnf:
    def __init__(s, n): s.nv = n; s.cl = []
    def new(s): s.nv += 1; return s.nv
    def xor_eq0(s, vs):
        # chain: t1 = v0^v1 ; ... ; final == 0
        if not vs: return
        cur = vs[0]
        for v in vs[1:]:
            t = s.new()
            for a in (0, 1):
                for b in (0, 1):
                    c = a ^ b  # t = cur^v
                    s.cl.append([(-cur if a else cur) * 1 if False else (cur if not a else -cur), (v if not b else -v), (t if c else -t)] if False else [ (-cur if not a else cur), (-v if not b else v), (t if c else -t)])
            cur = t
        s.cl.append([-cur])
    def atmost(s, xs, k):
        n = len(xs)
        if k >= n: return
        r = [[s.new() for _ in range(k)] for _ in range(n)]
        s.cl.append([-xs[0], r[0][0]])
        for j in range(1, k): s.cl.append([-r[0][j]])
        for i in range(1, n):
            s.cl.append([-xs[i], r[i][0]]); s.cl.append([-r[i-1][0], r[i][0]])
            for j in range(1, k):
                s.cl.append([-xs[i], -r[i-1][j-1], r[i][j]]); s.cl.append([-r[i-1][j], r[i][j]])
            s.cl.append([-xs[i], -r[i-1][k-1]])
    def write(s, path, units):
        with open(path, 'w') as f:
            f.write('p cnf %d %d\n' % (s.nv, len(s.cl) + len(units)))
            for c in s.cl: f.write(' '.join(map(str, c)) + ' 0\n')
            for u in units: f.write('%d 0\n' % u)
def run(cnf, tag):
    dr = cnf[:-4] + '.drat'
    p = subprocess.run(['nice', '-n', '10', CAD, '-q', '-t', '600', '--no-binary', cnf, dr], capture_output=True, text=True)
    res = {'tag': tag, 'rc': p.returncode}
    if p.returncode == 10:
        res['status'] = 'SAT'; vs = set()
        for ln in p.stdout.splitlines():
            if ln.startswith('v '):
                for x in ln[2:].split():
                    if 0 < int(x): vs.add(int(x))
        res['vars_true_first144'] = sorted(v - 1 for v in vs if v <= 144)
    elif p.returncode == 20:
        q = subprocess.run([DT, cnf, dr], capture_output=True, text=True, timeout=3600)
        res['status'] = 'UNSAT'; res['drat_verified'] = ('s VERIFIED' in q.stdout)
    else: res['status'] = 'OTHER'
    return res
def main():
    os.makedirs(OUT, exist_ok=True)
    out = {}
    for name, (l, m, A, B) in CODES.items():
        HX, HZ, n = build(l, m, A, B); lm = l * m
        orth = all(par(x & z) == 0 for x in HX for z in HZ)
        rx, rz = rank(HX), rank(HZ); k = n - rx - rz
        ux = sorted({tuple(supp(r)) for r in HX}); uz = sorted({tuple(supp(r)) for r in HZ})
        d = dict(n=n, orth=orth, rank_HX=rx, rank_HZ=rz, k=k, uniq_HX=len(ux), uniq_HZ=len(uz),
                 wts_HX=sorted({len(u) for u in ux}), wts_HZ=sorted({len(u) for u in uz}),
                 hist_HX=hist([sum(1 << c for c in u) for u in ux]), hist_HZ=hist([sum(1 << c for c in u) for u in uz]))
        for typ, Hs, Hd in (('HX', HX, HZ), ('HZ', HZ, HX)):
            # rowspace(Hs) = ker(Hd) ∩ ker(Ld), Ld = logicals(Hs, Hd) reps  (ops in ker(Hs) not in rowspace(Hd))
            Ld = logicals(Hs, Hd, n)
            need(rank(Hs) == n - rank(Hd + Ld), 'dim ' + name + typ)
            rows_uniq = ux if typ == 'HX' else uz
            for sec, units in (('L', [1]), ('R', [-(i + 1) for i in range(lm)] + [lm + 1])):
                for tag, wmax, block in (('le7', 7, False), ('w8extra', 8, True), ('ctl_le8_noblock', 8, False)):
                    cb = Cnf(n)
                    for r in Hd + Ld: cb.xor_eq0([c + 1 for c in supp(r)])
                    cb.atmost(list(range(1, n + 1)), wmax)
                    if block:
                        for u in rows_uniq:
                            if 0 in u: cb.cl.append([-(c + 1) for c in u])
                    path = '%s/%s_%s_%s_%s.cnf' % (OUT, name, typ, tag, sec)
                    cb.write(path, units)
                    r = run(path, tag); key = '%s_%s_%s' % (typ, tag, sec); d[key] = r
                    print(name, key, r['status'], r.get('drat_verified'), flush=True)
        out[name] = d
    out['hist_differs'] = ({json.dumps(out['AGY144']['hist_HX']), json.dumps(out['AGY144']['hist_HZ'])} != {json.dumps(out['QEC144']['hist_HX']), json.dumps(out['QEC144']['hist_HZ'])})
    json.dump(out, open(OUT + '/ac12_independent.json', 'w'), indent=1, sort_keys=True)
main()
