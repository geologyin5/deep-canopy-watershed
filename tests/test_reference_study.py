import hashlib
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scripts.reference_study import accumulate,season_references,target_resistance,summarize,reference_config,build,ROOT

class ReferenceStudyTests(unittest.TestCase):
    def test_exact_windows(self):
        windows=reference_config()["windows"]
        self.assertEqual([(w["start"],w["end"],w["min_obs"]) for w in windows],[(1990,1994,4),(1990,1999,6),(1990,2004,10),(1990,2013,15)])
    def test_paired_threshold(self):
        a=np.array([.5,.5,.1,.5]); b=np.array([.5,np.nan,.5,.5])
        base=accumulate([(a,b)]*4,(4,),[.6,.4],.3,4)
        np.testing.assert_allclose(base,[.5,np.nan,np.nan,.5],equal_nan=True)
    def test_common_support_and_deltas(self):
        cfg=reference_config();keys=[w["id"] for w in cfg["windows"]]
        arrays={"ndvi":np.array([.3,.3,.3,.3]),"nbr":np.array([.3,.3,.3,.3]),"water":np.array([0.,0.,1.,0.]),"all":np.array([True,True,True,False])}
        refs={k:np.array([.6,.6,.6,.6]) for k in keys}
        refs[keys[0]]=np.array([.4,np.nan,.6,.6])
        indiv,common=target_resistance(arrays,refs,cfg,[.6,.4])
        self.assertEqual(np.isfinite(indiv[keys[-1]]).sum(),2)
        self.assertTrue(all(np.isfinite(a).sum()==1 for a in common.values()))
        s=summarize(common[keys[0]],arrays["all"],common[keys[-1]])
        self.assertAlmostEqual(s["mean"],.75);self.assertAlmostEqual(s["mean_delta"],.25)
        self.assertAlmostEqual(s["mean_abs_delta"],.25)
        _,no=target_resistance(arrays,{keys[0]:refs[keys[0]]},cfg,[.6,.4]);self.assertFalse(no)
    def test_complete_window_gate_and_no_data(self):
        cfg={"windows":[{"id":"ref","start":1990,"end":1991,"min_obs":1}]}
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);p=root/"a.npz"
            np.savez(p,ndvi=np.array([.5]),nbr=np.array([.4]))
            e={"status":"sampled","archive":"a.npz","sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
            man={"grid":{"shape":[1]},"config":{"weights":[.6,.4],"baseline_ndvi_min":.3},"periods":{"1990-Q1":e}}
            refs,readiness,_=season_references(root,man,cfg,1)
            self.assertFalse(refs);self.assertEqual(readiness["ref"]["status"],"pending")
            man["periods"]["1991-Q1"]={"status":"no_eligible_scenes"}
            refs,readiness,src=season_references(root,man,cfg,1)
            self.assertEqual(readiness["ref"]["status"],"ready")
            self.assertEqual(readiness["ref"]["sampled"],1)
            self.assertAlmostEqual(refs["ref"][0],.46)
            self.assertEqual(src["1990-Q1"],e["sha256"])
            e["sha256"]="bad"
            with self.assertRaises(ValueError):season_references(root,man,cfg,1)
    def test_real_archive_no_early_estimates(self):
        d=build(ROOT,reference_config())
        for row in d["rows"]:
            self.assertGreaterEqual(int(row["quarter"][:4]),2014)
            if row["status"]!="ready": self.assertIsNone(row["mean"])
            if row["support"]=="common" and row["status"]=="ready":
                q=row["quarter"][-1]
                self.assertTrue(all(v["resolved"]==v["total"] for v in d["readiness"][q].values()))
