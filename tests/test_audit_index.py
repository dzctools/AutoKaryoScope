"""Compare indexed audit matching with the original nested scan."""
from copy import deepcopy
import random
import unittest
from synteny_plot.display_policy import apply_audit_to_blocks


def reference(blocks, audit):
    for b in blocks:
        b.update(displayStatus='normal', assessmentStatus='NOT_CALLED', assessmentStatuses=[],
                 assessmentReasons=[], biologicalNormality='not_asserted')
    for r in audit.get('records', []):
        if r.get('status') == 'CANDIDATE': continue
        for b in blocks:
            if any(k in r and r[k] != b[k] for k in ['pair', 'upper', 'lower']): continue
            a = r.get('anchor')
            if a and (a.get('upper') != [b['upper'], b['upperStart'], b['upperEnd']] or
                      a.get('lower') != [b['lower'], b['lowerStart'], b['lowerEnd']]): continue
            ri, qi = r.get('ref_interval'), r.get('qry_interval')
            if ri and not (b['upperStart'] < ri[1] and b['upperEnd'] > ri[0]): continue
            if qi and not (b['lowerStart'] < qi[1] and b['lowerEnd'] > qi[0]): continue
            if r['status'] not in b['assessmentStatuses']: b['assessmentStatuses'].append(r['status'])
            if r['reason'] not in b['assessmentReasons']: b['assessmentReasons'].append(r['reason'])
            b['assessmentStatus'] = 'UNCERTAIN' if 'UNCERTAIN' in b['assessmentStatuses'] else r['status']
    return blocks


def anchor(b):
    return dict(upper=[b['upper'], b['upperStart'], b['upperEnd']],
                lower=[b['lower'], b['lowerStart'], b['lowerEnd']])


class AuditIndex(unittest.TestCase):
    def compare(self, blocks, records):
        old, new = deepcopy(blocks), deepcopy(blocks)
        reference(old, dict(records=deepcopy(records)))
        self.assertIs(apply_audit_to_blocks(new, dict(records=deepcopy(records))), new)
        self.assertEqual(old, new)

    def test_randomized_equivalence_all_constraint_shapes(self):
        for seed in range(120):
            rng = random.Random(seed)
            blocks = [dict(pair=rng.randrange(3), upper='u'+str(rng.randrange(3)),
                           lower='q'+str(rng.randrange(3)), upperStart=i*10,
                           upperEnd=i*10+rng.randrange(1, 40), lowerStart=i*7,
                           lowerEnd=i*7+rng.randrange(1, 40), alignmentId=i) for i in range(80)]
            blocks.extend([dict(blocks[0], pair=1), blocks[0]])
            records = []
            for _ in range(100):
                b = rng.choice(blocks)
                r = dict(status=rng.choice(['NOT_EVALUATED', 'NO_SIGNAL', 'UNCERTAIN', 'CANDIDATE']),
                         reason='r'+str(rng.randrange(8)))
                for k in ('pair', 'upper', 'lower'):
                    if rng.randrange(2): r[k] = b[k] if rng.randrange(4) else None
                if rng.randrange(3):
                    r['anchor'] = anchor(b)
                    if rng.randrange(8) == 0: r['anchor']['upper'][1] += 1
                if rng.randrange(3) == 0: r['ref_interval'] = [b['upperEnd'], b['upperEnd']+10]
                if rng.randrange(3) == 0: r['qry_interval'] = [b['lowerStart'], b['lowerEnd']]
                records.append(r)
            with self.subTest(seed=seed): self.compare(blocks, records)

    def test_boundaries_duplicate_geometry_and_record_order(self):
        b = dict(pair=0, upper='u', lower='q', upperStart=0, upperEnd=10, lowerStart=100, lowerEnd=110)
        self.compare([b, dict(b, pair=1), dict(b, upperStart=10, upperEnd=20)], [
            dict(status='NOT_EVALUATED', reason='quality', anchor=anchor(b), pair=1),
            dict(status='NO_SIGNAL', reason='touching', ref_interval=[10, 20]),
            dict(status='UNCERTAIN', reason='global'), dict(status='NO_SIGNAL', reason='last', pair=0),
            dict(status='CANDIDATE'), dict(status='NO_SIGNAL', reason='tuple_anchor',
                  anchor=dict(upper=tuple(anchor(b)['upper']), lower=anchor(b)['lower']))])

    def test_empty_and_unhashable_constraints(self):
        self.compare([], [dict(status='NO_SIGNAL', reason='empty')])
        b = dict(pair=0, upper='u', lower='q', upperStart=0, upperEnd=10, lowerStart=20, lowerEnd=30)
        self.compare([b], [dict(status='NO_SIGNAL', reason='unhashable', pair=[0]),
                           dict(status='NO_SIGNAL', reason='bad_anchor',
                                anchor=dict(upper=['u', [], 10], lower=['q', 20, 30]))])

    def test_large_anchor_set_does_not_repeat_block_scans(self):
        class Counted(list):
            scans = 0
            def __iter__(self):
                self.scans += 1
                return super().__iter__()
        blocks = Counted(dict(pair=0, upper='u', lower='q', upperStart=i, upperEnd=i+1,
                              lowerStart=i, lowerEnd=i+1) for i in range(20000))
        records = [dict(status='NOT_EVALUATED', reason='low_mapq', anchor=anchor(b)) for b in blocks]
        blocks.scans = 0
        apply_audit_to_blocks(blocks, dict(records=records))
        self.assertLessEqual(blocks.scans, 3)
        self.assertTrue(all(b['assessmentReasons'] == ['low_mapq'] for b in blocks))

    def test_sticky_uncertainty_with_interleaved_status_and_scopes(self):
        b = dict(pair=0, upper='u', lower='q', upperStart=0, upperEnd=10, lowerStart=0, lowerEnd=10)
        self.compare([b, dict(b, pair=1)], [
            dict(status='UNCERTAIN', reason='repeat', pair=0),
            dict(status='NO_SIGNAL', reason='other'),
            dict(status='UNCERTAIN', reason='repeat', pair=0, flanks=['ignored metadata']),
            dict(status='NOT_EVALUATED', reason='last', pair=0),
            dict(status='UNCERTAIN', reason='repeat', pair=0, anchor={}, ref_interval=[]),
            dict(status='UNCERTAIN', reason='new', pair=0),
            dict(status='NO_SIGNAL', reason='end', pair=1)])

    def test_repeated_whole_pair_uncertainty_is_not_quadratic(self):
        class Probed(dict):
            lookups = 0
            def __getitem__(self, key):
                type(self).lookups += 1
                return super().__getitem__(key)
        blocks = [Probed(pair=0, upper='u', lower='q', upperStart=i, upperEnd=i+1,
                         lowerStart=i, lowerEnd=i+1) for i in range(2500)]
        records = [dict(status='UNCERTAIN', reason='gap_flanks_not_collinear', pair=0,
                        upper='u', lower='q', flanks=[i, i+1]) for i in range(2000)]
        apply_audit_to_blocks(blocks, dict(records=records))
        self.assertLess(Probed.lookups, 40 * len(blocks))
        self.assertTrue(all(b['assessmentStatus'] == 'UNCERTAIN' for b in blocks))


if __name__ == '__main__': unittest.main()
