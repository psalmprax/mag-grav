"""Independent exact controls for the joint calibration identified-set solver."""
from fractions import Fraction as F
import copy,itertools,random,unittest
from metrology.joint_interval import identify,verify
from metrology.benchmark_joint_interval import record

def rr(a,l,h):return {"coefficients":list(map(str,a)),"lower":str(l),"upper":str(h)}
def d(rows,c):return {"rows":rows,"target":list(map(str,c))}
def inner(a,b):return sum(x*y for x,y in zip(a,b,strict=True))

def det(matrix):
    # Independent Leibniz determinant, only for the tiny oracle dimensions.
    n=len(matrix)
    out=F(0)
    for p in itertools.permutations(range(n)):
        sign=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        term=F(sign)
        for i,j in enumerate(p):term*=matrix[i][j]
        out+=term
    return out

def independent_vertices(doc):
    c=list(map(F,doc["target"]));n=len(c);inequalities=[]
    for r in doc["rows"]:
        a=list(map(F,r["coefficients"]));inequalities += [(a,F(r["upper"])),([-v for v in a],-F(r["lower"]))]
    values=[]
    for combo in itertools.combinations(inequalities,n):
        A=[r for r,_ in combo];b=[h for _,h in combo];den=det(A)
        if not den:continue
        x=[]
        for j in range(n):
            B=[row[:] for row in A]
            for i in range(n):B[i][j]=b[i]
            x.append(det(B)/den)
        if all(inner(r,x)<=h for r,h in inequalities):values.append(inner(c,x))
    return min(values),max(values)

class JointTests(unittest.TestCase):
    def assertCertified(self,doc,status):
        r=identify(doc);self.assertEqual(r["status"],status,r);self.assertTrue(verify(doc,r));return r

    def test_exact_simple_interval(self):
        doc=d([rr([1],F(1,3),F(4,3)),rr([2],1,2)],[1])
        out=self.assertCertified(doc,"bounded")
        self.assertEqual(list(map(F,out["interval"])),[F(1,2),F(1)])

    def test_independent_vertex_oracle(self):
        rng=random.Random(93811)
        for idx in range(36):
            n=2+idx%2;truth=[F(rng.randint(-6,6),4) for _ in range(n)];rows=[]
            # Axes bound all variables; oblique rows make endpoints data-dependent.
            for j in range(n):
                e=[int(k==j) for k in range(n)]
                rows.append(rr(e,truth[j]-F(rng.randint(1,6),5),truth[j]+F(rng.randint(1,6),5)))
            for _ in range(4):
                a=[rng.randint(-3,3) for _ in range(n)];y=inner(a,truth)
                rows.append(rr(a,y-F(rng.randint(0,8),7),y+F(rng.randint(0,8),7)))
            c=[rng.randint(-3,3) for _ in range(n)]
            doc=d(rows,c);out=self.assertCertified(doc,"bounded")
            self.assertEqual(tuple(map(F,out["interval"])),independent_vertices(doc))

    def test_missing_reference_structural_null(self):
        doc=d([rr([1,1],1,2),rr([2,2],2,4)],[1,0])
        out=self.assertCertified(doc,"not_identified")
        self.assertNotEqual(inner([1,0],list(map(F,out["null_direction"]))),0)
        self.assertIn("feasibility not asserted",out["reason"])

    def test_rank_deficient_identified_sum(self):
        doc=d([rr([1,1],1,2),rr([2,2],2,4)],[1,1])
        out=self.assertCertified(doc,"bounded")
        self.assertEqual(out["rank"],1)
        self.assertEqual(list(map(F,out["interval"])),[F(1),F(2)])

    def test_shared_floor_does_not_shrink_with_repetition(self):
        # generic external calibration + nuisance, reference transfer unknown
        single=[rr([1,1,0],2,2),rr([0,1,1],1,1),rr([0,0,1],F(-1,4),F(1,4))]
        for copies in (1,4,50):
            doc=d(single[:2]*copies+single[2:],[1,0,0])
            out=self.assertCertified(doc,"bounded")
            self.assertEqual(list(map(F,out["interval"])),[F(3,4),F(5,4)])

    def test_farkas_incompatible_repeat(self):
        doc=d([rr([1],1,2),rr([1],3,4)],[1])
        out=self.assertCertified(doc,"inconsistent")
        bad=copy.deepcopy(out);bad["farkas"]=["0"]*4
        self.assertFalse(verify(doc,bad))

    def test_omitted_curvature_detected_not_a_signal(self):
        # Deliberately omit a cubic term from a noiseless abstract drift panel.
        doc=d([rr([1,t,t*t],t**3,t**3) for t in range(5)],[1,0,0])
        self.assertCertified(doc,"inconsistent")

    def test_tampered_bound_certificates_rejected(self):
        doc=d([rr([1,0],0,1),rr([0,1],0,1),rr([1,1],0,F(3,2))],[1,1])
        out=self.assertCertified(doc,"bounded")
        for field in ("value","parameters","dual"):
            bad=copy.deepcopy(out)
            if field=="value":bad["upper_certificate"][field]="99"
            else:bad["upper_certificate"][field][0]="99"
            self.assertFalse(verify(doc,bad),field)
        bad=copy.deepcopy(out);bad["interval"][0]="-99";self.assertFalse(verify(doc,bad))
        bad=copy.deepcopy(out);bad["rank"]=999;self.assertFalse(verify(doc,bad))
        changed=copy.deepcopy(doc);changed["rows"][2]["upper"]="1/2";self.assertFalse(verify(changed,out))

    def test_point_and_zero_rank(self):
        out=self.assertCertified(d([rr([1],F(5,7),F(5,7))],[1]),"bounded")
        self.assertEqual(out["interval"],["5/7","5/7"])
        self.assertCertified(d([rr([0],1,2)],[0]),"inconsistent")
        out=self.assertCertified(d([rr([0],-1,2)],[0]),"bounded")
        self.assertEqual(out["interval"],["0","0"])

    def test_input_guards(self):
        bad=d([rr([1],2,1)],[1])
        with self.assertRaises(ValueError):identify(bad)
        bad={"rows":[{"coefficients":[.123],"lower":"0","upper":"1"}],"target":[1]}
        with self.assertRaises(ValueError):identify(bad)
        bad=d([rr([1,1],0,1)],[1])
        with self.assertRaises(ValueError):identify(bad)
        bad={"rows":[{"coefficients":"1","lower":"0","upper":"1"}],"target":[1]}
        with self.assertRaises(ValueError):identify(bad)

    def test_shared_drift_assumption_ablation(self):
        from metrology.ablate_joint_interval import independent_drift,altered_reference
        r,doc,cert=record(67,True)
        independent=independent_drift(doc);separate=self.assertCertified(independent,"bounded")
        sl,sh=map(F,separate["interval"]);l,h=map(F,cert["interval"])
        self.assertLessEqual(sl,l);self.assertLessEqual(h,sh)
        bad=altered_reference(doc);self.assertCertified(bad,"inconsistent")
        flexible=self.assertCertified(independent_drift(bad),"bounded")
        self.assertEqual(flexible["interval"],separate["interval"])

    def test_against_live_stage_baseline(self):
        for paired in (False,True):
            for seed in range(23,28):
                receipt,doc,cert=record(seed,paired)
                self.assertGreaterEqual(receipt["width_reduction"],0)
                self.assertTrue(verify(doc,cert))
                self.assertEqual(receipt["exact_recurrence_checks"],48 if paired else 24)
                self.assertEqual(receipt["exact_telescoping_checks"],48 if paired else 24)

if __name__=="__main__":unittest.main()
