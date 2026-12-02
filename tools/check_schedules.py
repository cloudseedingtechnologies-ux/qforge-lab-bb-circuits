#!/usr/bin/env python3
"""Independent check of syndrome-extraction schedules for bivariate-bicycle codes (pure Python).
Model: ancilla X-check at translation 0 couples to L-data a (time tXL[i]) and R-data b (time tXR[j]);
Z-check at translation z couples to L-data z-b_j (time tZL[j]) and R-data z-a_i (time tZR[i]).
Valid iff (1) no data qubit and no ancilla is used twice in the same time step and (2) for every X/Z check pair the number of
shared data qubits on which the X gate comes BEFORE the Z gate is even (so the interleaved circuit measures commuting checks).
"""
import itertools, json, sys
def check(l, m, A, B, tXL, tXR, tZL, tZR):
    nA, nB = len(A), len(B)
    if not (len(tXL) == nA and len(tXR) == nB and len(tZL) == nB and len(tZR) == nA): return False
    if len(set(tXL) | set(tXR)) != nA + nB or len(set(tZL) | set(tZR)) != nA + nB: return False   # ancilla uses one slot per gate
    if len(set(tXL) | set(tZL)) != nA + nB or len(set(tXR) | set(tZR)) != nA + nB: return False   # data qubit uses one slot per gate (by translation invariance)
    sub = lambda u, v: ((u[0] - v[0]) % l, (u[1] - v[1]) % m)
    for z in itertools.product(range(l), range(m)):
        odd = 0
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                if sub(z, b) == tuple(x % mm for x, mm in zip(a, (l, m))) and tXL[i] < tZL[j]: odd += 1
                if sub(z, a) == tuple(x % mm for x, mm in zip(b, (l, m))) and tXR[j] < tZR[i]: odd += 1
        if odd % 2: return False
    return True
def main(path='data/ANTIGRAVITY_AC1_1_CERTIFIED.json'):
    d = json.load(open(path)); bad = 0; n = 0
    for cid, s in d['schedules'].items():
        A = [tuple(x) for x in s['A']]; B = [tuple(x) for x in s['B']]
        for name in ('naive_schedule', 'opt_schedule'):
            sc = s.get(name)
            if not sc: continue
            n += 1; ok = check(s['l'], s['m'], A, B, sc['tXL'], sc['tXR'], sc['tZL'], sc['tZR'])
            print(cid, name, 'depth', sc['depth'], 'OK' if ok else 'FAIL'); bad += (not ok)
    print(n, 'schedules,', bad, 'failures'); return 1 if bad else 0
if __name__ == '__main__': sys.exit(main(*sys.argv[1:]))
