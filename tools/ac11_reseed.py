"""Re-run selected AC1.1 simulation points with a FRESH seed using the lane's own worker (same circuits/decoder; new randomness) and compare with certified counts."""
import sys, json
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lane'))
import ANTIGRAVITY_ac1_1_schedule_and_stim as M
cert = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'ANTIGRAVITY_AC1_1_CERTIFIED.json')))
specs = {c['id']: c for c in M.CODES}
def sched(cid, lbl):
    s = cert['schedules'][cid]['opt_schedule' if lbl == 'opt' else 'naive_schedule']
    return (tuple(s['tXL']), tuple(s['tXR']), tuple(s['tZL']), tuple(s['tZR']))
pts = [('AGY-BB-144-16-12-w8', 'opt', 0.002, 2000), ('AGY-BB-144-16-12-w8', 'naive', 0.002, 2000),
       ('IBM-Gross-144-12-12-w6', 'opt', 0.003, 1000), ('AGY-BB-144-16-12-w8', 'opt', 0.003, 1000)]
out = []
for cid, lbl, p, shots in pts:
    r = M._sim_point_worker((specs[cid], lbl, sched(cid, lbl), p, shots, 424242, M.BPOSD_CFG, 'OSD_0'))
    ref = next(x for x in cert['simulation_results'] if x['code_id'] == cid and x['schedule'] == lbl and x['p'] == p and x['decoder_tag'] == 'OSD_0')
    out.append(dict(code=cid, sched=lbl, p=p, shots=shots, fresh_fails=r['block_fails'], cert_fails=ref['block_fails'], cert_shots=ref['shots'], fresh_wilson=r['block_fail_wilson95']))
    print(out[-1], flush=True)
json.dump(out, open('out_ac11_reseed.json', 'w'), indent=1)
