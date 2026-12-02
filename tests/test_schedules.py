"""Negative controls: planted schedule corruptions must be rejected. Run: python3 -m unittest discover -s tests"""
import json, os, sys, unittest, copy
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT + '/tools')
import check_schedules as C
d = json.load(open(ROOT + '/data/ANTIGRAVITY_AC1_1_CERTIFIED.json'))
s = d['schedules']['AGY-BB-144-16-12-w8']; A = [tuple(x) for x in s['A']]; B = [tuple(x) for x in s['B']]
def chk(sc): return C.check(s['l'], s['m'], A, B, sc['tXL'], sc['tXR'], sc['tZL'], sc['tZR'])
class T(unittest.TestCase):
    def test_all_certified_pass(self): self.assertEqual(C.main(ROOT + '/data/ANTIGRAVITY_AC1_1_CERTIFIED.json'), 0)
    def test_collision(self):
        sc = copy.deepcopy(s['opt_schedule']); sc['tXL'][0] = sc['tXL'][1]; self.assertFalse(chk(sc))
    def test_swap_breaks_commutation_or_collision(self):
        # exhaustive: some single swap of two entries within one list must be rejected for the optimized schedule
        sc0 = s['opt_schedule']; rejected = 0
        for key in ('tXL', 'tXR', 'tZL', 'tZR'):
            for i in range(4):
                for j in range(i + 1, 4):
                    sc = copy.deepcopy(sc0); sc[key][i], sc[key][j] = sc[key][j], sc[key][i]
                    rejected += (not chk(sc))
        self.assertGreater(rejected, 0)
    def test_wrong_length(self):
        sc = copy.deepcopy(s['opt_schedule']); sc['tXL'] = sc['tXL'][:3]; self.assertFalse(chk(sc))
if __name__ == '__main__': unittest.main()
