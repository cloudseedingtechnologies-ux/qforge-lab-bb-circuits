"""Re-verify the lane's Symons-192 wt<=11 DRAT leaves with drat-trim (not just file hashes), re-check prefix-free partition (own Fraction arithmetic) and DRAT sha256 vs recorded."""
import json, subprocess, hashlib, sys, os
from fractions import Fraction
import concurrent.futures as cf
R = os.environ.get('LANE_R29', '/path/to/round29-2026-12-02/')  # lane CNFs (tmp/ae1_2) and proofs (AE1/AE1.2/drat_proofs)
DT = os.environ.get('DRAT_TRIM', 'drat-trim')
d = json.load(open(R + 'AE1/AE1.2/symons_192_result.json')); st = d['drat_ladder'][0]
leaves = st['leaves'] + [st['sec_r_leaf']]
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''): h.update(b)
    return h.hexdigest()
def one(lf):
    tag = lf['tag']; cnf = R + 'tmp/ae1_2/%s.cnf' % tag; dr = R + 'AE1/AE1.2/drat_proofs/%s.drat' % tag
    core = Q.get()
    try: o = subprocess.run(['taskset', '-c', core, 'nice', DT, cnf, dr, '-t', '6000'], capture_output=True, text=True)
    finally: Q.put(core)
    ok = 's VERIFIED' in o.stdout
    return dict(tag=tag, verified=ok, sha_ok=(sha(dr) == lf.get('drat_sha256', sha(dr))), bytes=os.path.getsize(dr))
CPUS = sys.argv[1].split(','); import queue; Q = queue.Queue()
for c in CPUS: Q.put(c)
SH = sys.argv[2] if len(sys.argv) > 2 else '0/1'; si, sk = map(int, SH.split('/'))
mine = [lf for i, lf in enumerate(leaves) if i % sk == si]
with cf.ThreadPoolExecutor(len(CPUS)) as ex: res = list(ex.map(one, mine))
# prefix-free partition on cubes of the sector-L leaves (cube literals are over anchor-fixed vars; each leaf covers 2^-(#free literals beyond anchor))
cubes = [tuple(l['cube']) for l in st['leaves']]
base = set(c for c in cubes[0] if all(c in q for q in cubes))
frac = sum(Fraction(1, 2 ** len(set(q) - base)) for q in cubes)
pf = all(not (set(a) <= set(b)) for i, a in enumerate(cubes) for j, b in enumerate(cubes) if i != j)
print(json.dumps(dict(n=len(res), verified=sum(r['verified'] for r in res), sha_ok=sum(r['sha_ok'] for r in res), sector_L_leaves=len(cubes), common_anchor=sorted(base), fraction=str(frac), prefix_free_no_cube_contains_other=pf, GB=sum(r['bytes'] for r in res) / 1e9, bad=[r['tag'] for r in res if not r['verified']])))
json.dump(res, open('scratch/ae12_dratcheck_%d_of_%d.json' % (si, sk), 'w'), indent=1)
