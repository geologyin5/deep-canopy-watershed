import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scripts.disturbance_research import classify,feature_grid,spatial_split,ridge_fit,predict,skill,build,ROOT,classification_map

CFG=json.loads((ROOT/"config/disturbance-research.json").read_text())

class DisturbanceTests(unittest.TestCase):
    def test_label_evidence_and_missing_following(self):
        pre=np.array([.8,.8,.8,.8,.8,.8,np.nan,.8])
        now=np.array([.79,.5,.5,.5,.5,np.nan,np.nan,.5])
        after=np.array([np.nan,np.nan,.79,.55,.72,np.nan,np.nan,.79])
        pw=np.zeros(8);water=np.array([0,0,0,0,0,1,np.nan,0])
        cv=(np.array([41]*8),np.array([41]*7+[23]),np.array([41]*7+[22]),[41],[22,23,24])
        labels,f=classify(pre,now,after,pw,water,np.ones(8,bool),.1,.03,cv)
        np.testing.assert_array_equal(labels,[1,2,3,4,5,6,0,7])
        self.assertTrue(f["rebound"][7]);self.assertTrue(f["conversion_candidate"][7])
        self.assertFalse(f["persistent"][1]);self.assertFalse(f["rebound"][1])
    def test_conversion_requires_three_valid_years(self):
        blank=np.full(3,np.nan);mask=np.ones(3,bool)
        labels,f=classify(blank,blank,blank,blank,blank,mask,.1,.03,(np.array([41,41,41]),np.array([22,22,22]),np.array([0,41,23]),[41],[22,23]))
        np.testing.assert_array_equal(labels,[0,0,7])
        np.testing.assert_array_equal(f["cover_three_years"],[False,True,True])
    def test_memory_only_prior_inputs(self):
        h=np.array([[.8,.5],[.6,.6],[.7,np.nan],[.9,.8]])
        s,m,valid=feature_grid(h,np.array([.6,.6]),np.array([.4,.4]),3,.1)
        self.assertEqual(s.shape,(2,6));self.assertEqual(m.shape,(2,9))
        np.testing.assert_array_equal(valid,[True,False])
        self.assertAlmostEqual(m[0,6],.3);self.assertAlmostEqual(m[0,7],1/3);self.assertAlmostEqual(m[0,8],.1)
    def test_spatial_buffer(self):
        hold,train,block=spatial_split((44,120),10,5)
        self.assertFalse(np.any(hold&train))
        self.assertFalse(set(block[hold])&set(block[train]))
        held_cols=np.unique(np.nonzero(hold)[1]//10);train_cols=np.unique(np.nonzero(train)[1]//10)
        self.assertGreater(min(abs(a-b) for a in held_cols for b in train_cols),1)
    def test_ridge_bounds_and_constant_features(self):
        x=np.array([[0,1],[1,1],[2,1],[3,1]],float);y=np.array([0,.2,.6,1])
        model=ridge_fit(x,y,1)
        p=predict(model,np.array([[-100,1],[100,1]]))
        np.testing.assert_array_equal(p,[0,1])
    def rows(self):
        rows=[];rng=np.random.default_rng(91);n=120
        test=np.arange(n)%2==0;train=~test;block=np.arange(n)//2*2+(~test).astype(int)
        for y in range(2018,2024):
            state=rng.random((n,6));memory=np.column_stack([state,rng.random((n,3))])
            target=.05+.7*memory[:,6]
            rows.append({"year":y,"quarter":f"{y}-Q1","state":state,"memory":memory,"actual":target,"train":train,"test":test,"block":block})
        return rows
    def test_fixed_holdout_and_no_label_leakage(self):
        cfg={**CFG,"minimum_rows":10,"minimum_blocks":2}
        rows=self.rows();r,maps=skill(rows,cfg)
        self.assertEqual(r["status"],"retrospective_holdout_ready")
        self.assertEqual(r["train"]["years"],[2018,2019,2020,2021])
        self.assertEqual(r["test"]["years"],[2022,2023])
        self.assertGreater(r["memory_mae_improvement"],0)
        self.assertEqual(len(maps),2)
        for _,mask,values in maps:
            self.assertTrue(np.isnan(values["memory"][~mask]).all())
        for row in rows:
            # Change every outcome excluded from fit, including test-year and held-out location labels.
            excluded=(row["year"]>=2022)|row["test"]
            row["actual"][excluded]=1-row["actual"][excluded]
        r2,_=skill(rows,cfg)
        self.assertEqual(r["fitted_parameters"],r2["fitted_parameters"])
        self.assertNotEqual(r["metrics"],r2["metrics"])
    def test_coverage_gate(self):
        r,m=skill(self.rows()[:4],CFG)
        self.assertEqual(r["status"],"insufficient_data");self.assertEqual(r["metrics"],{});self.assertEqual(m,[])
    def test_map_missing_and_tied_classes(self):
        grid={"epsg":32615,"transform":[120,0,250000,0,-120,3300000],"shape":[2,2]}
        labels=np.array([[1,3],[0,0]])
        g=classification_map(grid,labels,{"x":labels==3},5)
        p=g["features"][0]["properties"]
        self.assertIsNone(p["code"]);self.assertEqual(p["n"],2);self.assertEqual(p["evidence"]["x"],1)
        self.assertEqual(classification_map(grid,np.zeros((2,2)),{},5)["features"],[])
    def test_real_archive_no_fabrication(self):
        with tempfile.TemporaryDirectory() as tmp:
            r=build(ROOT,CFG,Path(tmp))
            self.assertTrue((Path(tmp)/"report.json").is_file())
            if r["prediction"]["status"]!="retrospective_holdout_ready":
                self.assertEqual(r["prediction"]["metrics"],{})
                self.assertFalse(list(Path(tmp).glob("*-holdout.geojson")))
            for row in r["periods"]:
                if row["status"]=="waiting_for_evidence":self.assertNotIn("map",row)
