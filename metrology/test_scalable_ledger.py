import copy
from fractions import Fraction as Q
import random
import unittest
from unittest.mock import patch
from metrology.scalable_ledger import analyze,replay
from metrology.test_ledger_reconciliation import vertex_oracle_2d


def record(rows,bounds,alt=None):
    n=len(bounds); qids=[f'q{i}' for i in range(len(rows))]; uids=[f'u{i}' for i in range(n)]
    def model(mid,arows,abounds):
        usage=[[] for _ in uids]; errors={}
        for k,(_,a) in zip(qids,arows,strict=True):
            errors[k]={uids[j]:str(v) for j,v in a.items() if v}
            for j,v in a.items():
                if v:usage[j].append(k)
        return {'id':mid,'rationale':'Declared synthetic affine coefficient variant',
                'expected_uncertainties':uids,
                'nuisances':[{'id':k,'lower':str(l),'upper':str(h),'kind':'independent' if len(use)==1 else 'shared','quantities':use} for k,(l,h),use in zip(uids,abounds,usage,strict=True)],'errors':errors}
    ms=[model('model-0',rows,bounds)]
    if alt is not None:ms.append(model('model-1',*alt))
    return {'unit':'generic','coverage_note':'Synthetic declared finite set; no external completeness inference',
            'expected_quantities':qids,'measurements':[{'id':k,'unit':'generic','nominal':str(-b)} for k,(b,a) in zip(qids,rows,strict=True)],
            'balances':[{'id':f'b{i}','terms':{k:1}} for i,k in enumerate(qids)],
            'expected_models':[m['id'] for m in ms],'models':ms}


def small_panel(count=80):
    rng=random.Random(92017013); out=[]
    for i in range(count):
        bounds=((-2,2),(-2,2));x=Q(rng.randint(-6,6),3);y=Q(rng.randint(-6,6),3)
        rows=[]
        for j in range(2+i%4):
            a=rng.choice((-4,-3,-2,-1,1,2,3,4));b=rng.choice((-4,-3,-2,-1,1,2,3,4));rhs=a*x+b*y
            if i%2 and j==0:rhs+=Q(1,5)
            rows.append((rhs,{0:a,1:b}))
        oracle=vertex_oracle_2d([(-v,(a[0],a[1])) for v,a in rows],bounds)
        r=record(rows,bounds); result=analyze(r);out.append((oracle,result['models'][0]['status'],replay(r,result)))
    return out


def large_panel():
    rng=random.Random(620923);out=[]
    for n in (16,32,64,128,256):
        bounds=[(-1,1)]*n
        for k in range(4):
            # Exact planted witness, plus intentionally contradictory duplicate
            # equation on odd cases: subtraction is independent exact oracle.
            x=[Q(rng.randint(-2,2),3) for _ in range(n)]
            rows=[(x[i]+2*x[(i+1)%n],{i:1,(i+1)%n:2}) for i in range(n)]
            if k%2:
                b,a=rows[rng.randrange(n)];rows.append((b+Q(1,7),dict(a)))
            if k%2==0:
                assert all(sum((v*x[i] for i,v in a.items()),Q(0))==b for b,a in rows)
            else:
                assert any(a==rows[-1][1] and b!=rows[-1][0] for b,a in rows[:-1])
            r=record(rows,bounds);result=analyze(r)
            out.append((n,k%2==0,result['models'][0]['status'],replay(r,result),len(result['models'][0]['certificate'] or {})))
    return out


class ScalableLedgerTests(unittest.TestCase):
    def test_exact_oracle_80(self):
        rows=small_panel();self.assertEqual(len(rows),80)
        self.assertTrue(all(('consistent' if truth else 'inconsistent')==status and proof for truth,status,proof in rows))
        self.assertGreater(sum(not x[0] for x in rows),25)

    def test_large_16_to_256(self):
        rows=large_panel();self.assertEqual(len(rows),20)
        self.assertTrue(all(('consistent' if truth else 'inconsistent')==status and proof for _,truth,status,proof,_ in rows))

    def test_bound_conflict_not_only_duplicate_equation(self):
        r=record([(2,{0:1,1:1}),(Q(3,2),{0:1,1:-1})],[(-1,1),(-1,1)])
        o=analyze(r);self.assertEqual(o['models'][0]['status'],'inconsistent');self.assertTrue(replay(r,o));self.assertTrue(all(Q(l)<=0<=Q(h) for l,h in o['models'][0]['intervals'].values()))

    def test_lp_feasible_free_variable(self):
        r=record([(Q(9,5),{0:1,1:1})],[(0,1),(0,1)])
        o=analyze(r);self.assertEqual(o['models'][0]['status'],'consistent');self.assertTrue(replay(r,o))
        self.assertEqual(sum(map(Q,o['models'][0]['certificate'].values())),Q(9,5))

    def test_uncertainty_model_coverage(self):
        a=[(1,{0:1}),(-1,{0:1})];b=[(1,{0:1}),(-1,{0:-1})]
        r=record(a,[(-1,1)],alt=(b,[(-1,1)]));o=analyze(r)
        self.assertEqual([x['status'] for x in o['models']],['inconsistent','consistent']);self.assertEqual(o['status'],'some_declared_model_consistent');self.assertTrue(replay(r,o))
        forged=copy.deepcopy(o);forged['models'].pop();forged['status']='all_declared_models_inconsistent';self.assertFalse(replay(r,forged))
        missing=copy.deepcopy(r);missing['models'].pop()
        with self.assertRaises(ValueError):analyze(missing)

    def test_invalid_uncertainty_declarations(self):
        r=record([(1,{0:1}),(-1,{0:1})],[(-1,1)])
        for mutation in [lambda m:m['expected_uncertainties'].append('missing'),lambda m:m['nuisances'][0].update(kind='independent'),lambda m:m['nuisances'][0]['quantities'].pop(),lambda m:m['errors'].pop('q0'),lambda m:m['errors']['q0'].update(ghost='1'),lambda m:m.update(rationale='')]:
            t=copy.deepcopy(r);mutation(t['models'][0]);
            with self.assertRaises(ValueError):analyze(t)

    def test_hash_and_proof_tamper(self):
        for r in [record([(1,{0:1}),(-1,{0:1})],[(-1,1)]),record([(1,{0:1}),(1,{0:1})],[(-1,1)])]:
            o=analyze(r);self.assertTrue(replay(r,o))
            for k,v in [('record_sha256','0'*64),('coverage','complete'),('status','unresolved')]:
                t=copy.deepcopy(o);t[k]=v;self.assertFalse(replay(r,t))
            for k,v in [('certificate',{}),('aggregate_interval',['99','99']),('status','abstain')]:
                t=copy.deepcopy(o);t['models'][0][k]=v;self.assertFalse(replay(r,t))
        t=copy.deepcopy(r);t['coverage_note']='Different declaration';self.assertFalse(replay(t,o))

    def test_force_budget_abstention(self):
        r=record([(1,{0:1}),(-1,{0:1})],[(-1,1)])
        with patch('metrology.scalable_ledger.NNZMAX',1):o=analyze(r)
        self.assertEqual(o['status'],'unresolved');self.assertFalse(replay(r,o))
        r=record([(2,{0:1,1:1}),(Q(3,2),{0:1,1:-1})],[(-1,1),(-1,1)])
        with patch('metrology.scalable_ledger.lp_farkas',return_value=None):o=analyze(r)
        self.assertEqual(o['status'],'unresolved');self.assertEqual(o['models'][0]['status'],'abstain');self.assertFalse(replay(r,o))

    def test_numerical_status_never_certifies(self):
        r=record([(2,{0:1,1:1}),(Q(3,2),{0:1,1:-1})],[(-1,1),(-1,1)])
        with patch('metrology.scalable_ledger.lp_farkas',return_value={0:Q(1)}):o=analyze(r)
        self.assertEqual(o['status'],'unresolved')

    def test_tiny_exact_contradiction_without_lp(self):
        r=record([(0,{0:1}),(Q(1,10**70),{0:1})],[(-1,1)])
        with patch('metrology.scalable_ledger.lp_farkas',side_effect=AssertionError):o=analyze(r)
        self.assertEqual(o['status'],'all_declared_models_inconsistent');self.assertTrue(replay(r,o))

    def test_maximum_shape_and_correlated_cancellation(self):
        n=256; rows=[]
        for j in range(512):
            i=j%n;rows.extend(((0,{i:1}),(0,{i:1})))
        r=record(rows,[(-1,1)]*n)
        r['balances']=[{'id':f'pair-{j}','terms':{f'q{2*j}':1,f'q{2*j+1}':-1}} for j in range(512)]
        o=analyze(r);self.assertEqual(o['status'],'some_declared_model_consistent');self.assertTrue(replay(r,o))
        self.assertEqual(o['models'][0]['aggregate_interval'],['0','0']);self.assertEqual(len(o['models'][0]['intervals']),512)

    def test_sparse_replay_has_no_solver_dependency(self):
        r=record([(1,{0:1}),(-1,{0:1})],[(-1,1)]);o=analyze(r)
        with patch('metrology.scalable_ledger.lp_farkas',side_effect=AssertionError),patch('metrology.scalable_ledger.exact_echelon',side_effect=AssertionError):self.assertTrue(replay(r,o))


if __name__=='__main__':unittest.main()
