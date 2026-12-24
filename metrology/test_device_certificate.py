from unittest import TestCase
from itertools import product
from copy import deepcopy
from metrology.device_certificate import reference_hash, verify_case, certify, SHAPES
from metrology.paired_latency import design, digest, decide


def example(shape,replica):
    # Synthetic timing records exercise the verifier only. They are never
    # published as GPU benchmark evidence.
    configs={"raw":list(product((1,2,4,6),(64,128,256))),
             "triton":list(product((16,32,64),(32,64),(16,32)))}
    times={str((k,s)):[100+i]*8 for k,options in configs.items() for i,s in enumerate(options)}
    methods=[("torch_mm",()),("triton",configs["triton"][0]),("raw",configs["raw"][0])]
    plan=design([str(i+1000*replica) for i in range(100,124)],list(map(str,methods)),814+replica)
    rows=[]
    for i,order in zip(plan["inputs"],plan["orders"]):
        h=reference_hash(shape,int(i))
        rows.append(dict(input=i,order=order,ns={"base":200,"fixed":150,"trial":100},
                         output={k:h for k in ("base","fixed","trial")}))
    return dict(shape=list(shape),expanded_bytes=4*shape[1]*shape[2],tuning_ns=100,
                calibration=times,plan=plan,commitment=digest(plan),rows=rows,
                result=decide(plan,digest(plan),rows))


class DeviceTests(TestCase):
    def test_replay_and_reject(self):
        shape=(5,7,9)
        good=example(shape,0)
        self.assertEqual(verify_case(good,shape,0)["winner"],"trial")
        bad=deepcopy(good)
        for k in bad["rows"][0]["output"]:
            bad["rows"][0]["output"][k]="a"*64
        bad["result"]=decide(bad["plan"],bad["commitment"],bad["rows"])
        with self.assertRaises(ValueError):
            verify_case(bad,shape,0)
        with self.assertRaises(ValueError):
            certify([dict(status="unavailable"),dict(status="unavailable")])

    def test_replicated_receipts(self):
        from unittest.mock import patch
        fields={k:"synthetic-test" for k in ("gpu","torch","triton","cupy",
                 "driver","runtime","capability","source")}
        shapes=((5,7,9),(3,4,6))
        reports=[dict(fields,status="measured",replica=i,
                      cases=[example(shape,i) for shape in shapes]) for i in range(2)]
        with patch("metrology.device_certificate.SHAPES",shapes):
            self.assertTrue(certify(reports)["passed"])
            split=[dict(r,protocol=2,pid=100+i,host="fixture",pci_bus="0000:01:00.0")
                   for i,r in enumerate(reports)]
            self.assertTrue(certify(split)["passed"])
            for key,value in (("pid",100),("pci_bus","different"),("host","different")):
                forged=deepcopy(split)
                forged[1][key]=value
                with self.assertRaises(ValueError):
                    certify(forged)
            forged=deepcopy(reports)
            forged[1]["driver"]="different"
            with self.assertRaises(ValueError):
                certify(forged)
            forged=deepcopy(reports)
            forged[1]["replica"]=0
            with self.assertRaises(ValueError):
                certify(forged)
