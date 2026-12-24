from unittest import TestCase
from copy import deepcopy
from metrology.causal_audit import verify_graph, verify_product
from metrology.series_audit import prove


class CausalAuditTests(TestCase):
    def test_reject_tampering(self):
        b=[[1,2],[1,3]]
        g=dict(pass_name="common",nodes=[[-1,1],[0,2],[0,3]],
               leaves=[1,2],final_queries=[0,1,2],rotation=None)
        self.assertTrue(verify_graph(b,g))
        for field,value in (("leaves",[2,1]),("final_queries",[0,1]),("nodes",[[-1,1],[0,2],[1,3]])):
            bad=dict(g,**{field:value})
            with self.assertRaises(ValueError):
                verify_graph(b,bad)
        bad=deepcopy(g)
        bad["nodes"].append([-1,9])
        bad["final_queries"].append(3)
        with self.assertRaises(ValueError):
            verify_graph(b,bad)

    def test_bilinear_and_series(self):
        circuit=[[[1,0],[1,0],[1,-1]],[[0,1],[0,1],[-1,-1]],[[1,1],[1,1],[0,1]]]
        self.assertTrue(verify_product(circuit))
        circuit[2][2][1]=-1
        with self.assertRaises(ValueError):
            verify_product(circuit)
        b=[dict(start=1,step=4,bend=3,signs=[-1,1]),
           dict(start=2,step=5,bend=3,signs=[-1,1])]
        self.assertEqual(prove(b,128)["degree"],128)
        b[0]["step"]=3
        with self.assertRaises(ValueError):
            prove(b,128)

    def test_graph_admission(self):
        from metrology.graph_admission import admit
        reports=[]
        circuit={"products":3,"additions":5,"supports":1,"terms":[
            [[1,0],[1,0],[1,-1]],[[0,1],[0,1],[-1,-1]],[[1,1],[1,1],[0,1]]]}
        for i in range(3):
            batch=[[i,10],[i,11]]
            dense=dict(pass_name="dense",nodes=[[-1,i],[0,10],[-1,i],[2,11]],
                       leaves=[1,3],final_queries=[0,1,2,3],rotation=None)
            common=dict(pass_name="common",nodes=[[-1,i],[0,10],[0,11]],
                        leaves=[1,2],final_queries=[0,1,2],rotation=None)
            live=dict(common,pass_name="live",final_queries=[1,2])
            synth=dict(live,pass_name="synthesized",rotation=circuit)
            records=[dict(plan=p,ns=[t,t],compute_seconds=2*t/1e9,max_abs=e,
                          matching_tokens=2,logit_sha256=h*64,qualified=True)
                     for p,t,e,h in ((dense,100,0,"a"),(common,70,0,"a"),
                                     (live,69,0,"a"),(synth,60,1e-6,"b"))]
            reports.append(dict(batch=batch,shape={"depth":1},parameters=10,
                                origin="generated",seed=3,threads=1,records=records))
        result=admit(reports)
        self.assertEqual(result["selected"],"common")
        self.assertEqual([x["accepted"] for x in result["history"]],[True,False,False])
        bad=deepcopy(reports)
        bad[1]["records"][1]["compute_seconds"]=0
        with self.assertRaises(ValueError):
            admit(bad)
        with self.assertRaises(ValueError):
            admit([reports[0],reports[0],reports[2]])
