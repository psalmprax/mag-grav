import copy
from fractions import Fraction as Q
import itertools
import random
import unittest
from unittest.mock import patch
from metrology.ledger_reconciliation import analyze, replay


def record(rows, bounds=((-1,1),), unit='unit'):
    ids=[f'u{i}' for i in range(len(bounds))]
    q=[{'id':f'q{i}','unit':unit,'nominal':str(c),'errors':dict(zip(ids,map(str,a),strict=True))} for i,(c,a) in enumerate(rows)]
    return {'unit':unit,'expected_quantities':[r['id'] for r in q],
            'nuisances':[{'id':k,'lower':str(l),'upper':str(h)} for k,(l,h) in zip(ids,bounds,strict=True)],
            'quantities':q,'balances':[{'id':f'b{i}','terms':{r['id']:1}} for i,r in enumerate(q)]}


def vertex_oracle_2d(rows,bounds):
    """Independent exact two-variable oracle: enumerate candidate vertices by determinant."""
    lines=[(Q(1),Q(0),Q(bounds[0][i])) for i in range(2)]+[(Q(0),Q(1),Q(bounds[1][i])) for i in range(2)]
    lines += [(Q(a),Q(b),-Q(c)) for c,(a,b) in rows]
    for (a,b,c),(d,e,f) in itertools.combinations(lines,2):
        det=a*e-b*d
        if not det: continue
        x=(c*e-b*f)/det;y=(a*f-c*d)/det
        if bounds[0][0]<=x<=bounds[0][1] and bounds[1][0]<=y<=bounds[1][1] and all(c+a*x+b*y==0 for c,(a,b) in rows):
            return True
    return False


def panel():
    rng=random.Random(741015)
    results=[]
    for case in range(120):
        bounds=((-2,2),(-2,2)); x=Q(rng.randint(-6,6),3); y=Q(rng.randint(-6,6),3)
        rows=[]
        for i in range(2+case%3):
            a=rng.randint(-3,3); b=rng.randint(-3,3)
            if a==b==0:a=1
            c=-a*x-b*y
            if case%2 and i==0: c+=Q(1,3)
            rows.append((c,(a,b)))
        r=record(rows,bounds); out=analyze(r); truth=vertex_oracle_2d(rows,bounds)
        per_window=all(Q(l)<=0<=Q(h) for l,h in out['individual_intervals'].values())
        results.append((truth,out['status']=='jointly_consistent',per_window,replay(r,out)))
    return results


class LedgerReconciliationTests(unittest.TestCase):
    def test_artifact_explains_nominal_nonzero(self):
        r=record([(1,(1,)),(1,(1,))]); out=analyze(r)
        self.assertEqual(out['status'],'jointly_consistent'); self.assertEqual(out['certificate'],{'u0':'-1'}); self.assertTrue(replay(r,out))

    def test_marginal_acceptance_and_aggregate_cancellation_do_not_imply_joint(self):
        r=record([(1,(1,)),(-1,(1,))]); out=analyze(r)
        self.assertEqual(out['individual_intervals'],{'b0':['0','2'],'b1':['-2','0']}); self.assertEqual(out['aggregate_interval'],['-2','2']); self.assertEqual(out['status'],'jointly_inconsistent'); self.assertTrue(replay(r,out))

    def test_repeated_shared_uncertainty_not_divided(self):
        r=record([(0,(1,))]*16);out=analyze(r)
        self.assertEqual(out['aggregate_interval'],['-16','16']);self.assertTrue(replay(r,out))

    def test_correlation_cancels_only_with_exact_opposite_coefficients(self):
        r=record([(0,(1,)),(0,(-1,))]);out=analyze(r)
        self.assertEqual(out['aggregate_interval'],['0','0']);self.assertEqual(out['individual_intervals']['b0'],['-1','1'])

    def test_signed_quantity_ledger(self):
        r=record([(10,(1,)),(7,(1,)),(3,(0,))]);r['balances']=[{'id':'input_minus_output_minus_change','terms':{'q0':1,'q1':-1,'q2':-1}}];out=analyze(r)
        self.assertEqual(out['individual_intervals']['input_minus_output_minus_change'],['0','0']); self.assertTrue(replay(r,out))

    def test_cannot_discard_independent_artifact_bound(self):
        r=record([(2,(1,1)),(2,(1,-1))],((-1,1),(-1,1)))
        out=analyze(r); self.assertEqual(out['status'],'jointly_inconsistent')
        r['nuisances'][0]['lower']=-2
        self.assertEqual(analyze(r)['status'],'jointly_consistent')

    def test_schema_rejects_bad_inputs(self):
        base=record([(1,(1,)),(-1,(1,))]);variants=[]
        for mutate in [lambda r:r['expected_quantities'].append('missing'),lambda r:r['quantities'][0].update(unit='different'),lambda r:r['quantities'][0]['errors'].update(unknown=1),lambda r:r['nuisances'][0].update(lower='7'),lambda r:r['quantities'][0].update(nominal=True),lambda r:r['quantities'][0].update(nominal=1.2),lambda r:r['quantities'][0].update(nominal='1e999999999'),lambda r:r['quantities'].append(r['quantities'][0]),lambda r:r['balances'].pop(),lambda r:r['balances'][0].update(terms={'q0':0}),lambda r:r['quantities'][0].pop('errors')]:
            r=copy.deepcopy(base);mutate(r);variants.append(r)
        for r in variants:
            with self.subTest(r=r),self.assertRaises(ValueError):analyze(r)

    def test_tampering_is_rejected(self):
        for r in [record([(1,(1,)),(-1,(1,))]),record([(1,(1,)),(1,(1,))])]:
            out=analyze(r)
            for k,v in [('record_sha256','0'*64),('aggregate_interval',['0','0']),('certificate',None),('certificate',[]),('status','abstain_complexity')]:
                forged=copy.deepcopy(out);forged[k]=v
                self.assertFalse(replay(r,forged))
            changed=copy.deepcopy(r);changed['quantities'][0]['nominal']='7';self.assertFalse(replay(changed,out))
        bad=analyze(record([(1,(1,)),(-1,(1,))]));bad['certificate']=['0']*len(bad['certificate']);self.assertFalse(replay(record([(1,(1,)),(-1,(1,))]),bad))

    def test_abstention_not_certificate(self):
        r=record([(1,(1,1)),(1,(-1,1))],((-1,1),(-1,1)))
        with patch('metrology.ledger_reconciliation.MAX_ROWS',1):out=analyze(r)
        self.assertEqual(out['status'],'abstain_complexity');self.assertFalse(replay(r,out))

    def test_independent_exact_oracle_120(self):
        out=panel();self.assertEqual(len(out),120)
        self.assertTrue(all(a==b and verify for a,b,_,verify in out))
        self.assertGreater(sum(not a and marginal for a,_,marginal,_ in out),10)
        self.assertGreater(sum(a for a,_,_,_ in out),50)
        self.assertGreater(sum(not a for a,_,_,_ in out),20)


if __name__=='__main__':unittest.main()
