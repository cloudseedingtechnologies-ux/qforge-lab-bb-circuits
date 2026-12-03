"""Structural check of the lane's Symons-192 wt<=12 sector-L leaf CNFs: all leaves share the same non-unit clause set; each leaf's unit clauses are exactly its recorded cube (plus common units)."""
import json, glob, collections, os
R = os.environ.get('LANE_R29', '/path/to/round29-2026-12-02/')  # lane CNFs (tmp/ae1_2) and proofs (AE1/AE1.2/drat_proofs)
st = json.load(open(R + 'AE1/AE1.2/symons_192_result.json'))['drat_ladder'][0] if 'drat_ladder' in json.load(open(R + 'AE1/AE1.2/symons_192_result.json')) else json.load(open(R + 'AE1/AE1.2/ANTIGRAVITY_AE1_2_CERTIFIED.json'))['symons_192']['drat_ladder'][0]
base = None; ok = True; hdr = set(); unit_extra = collections.Counter()
for lf in st['leaves']:
    cl = [tuple(map(int, l.split()[:-1])) for l in open(R + 'tmp/ae1_2/%s.cnf' % lf['tag']) if l and l[0] not in 'pc']
    nonunit = frozenset(c for c in cl if len(c) > 1); units = set(c[0] for c in cl if len(c) == 1)
    base = base or nonunit
    if nonunit != base: ok = False; print('NONUNIT DIFF', lf['tag'])
    if not set(lf['cube']) <= units: ok = False; print('CUBE NOT ENFORCED', lf['tag'])
    unit_extra[frozenset(units - set(lf['cube']))] += 1
print(json.dumps(dict(leaves=len(st['leaves']), same_nonunit_clauses=ok, n_nonunit=len(base), extra_unit_sets=[(sorted(k), v) for k, v in unit_extra.items()])))
