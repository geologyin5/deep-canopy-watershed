import unittest
import numpy as np
from scripts.harvey_model import design_ridge,splits,evaluate,precipitation,hydrology,dates

class ModelTests(unittest.TestCase):
    def test_buffer_and_partition(self):
        x=np.arange(100)
        count=np.zeros(100,int)
        for i,train,test in splits(x,100,10):
            count+=test
            self.assertFalse((train&test).any())
            self.assertGreater(np.min(np.abs(x[train,None]-x[test])),10)
        self.assertTrue((count==1).all())
    def test_heldout_training_only(self):
        x=np.arange(100.).reshape(-1,1);y=2*x[:,0]+3
        train=np.arange(100)<80;test=~train
        a=design_ridge(x,y,train,test,penalty=0)
        np.testing.assert_allclose(a,y[test],atol=1e-8)
        y[test]+=9999
        np.testing.assert_allclose(a,design_ridge(x,y,train,test,penalty=0))
    def test_ablations_common_support(self):
        r,c=np.indices((20,100));r=r.ravel();c=c.ravel()
        x=np.stack((r,c),axis=1).astype(float);y=c*.1
        rows=evaluate(x,y,(r,c),{"precondition":[0],"terrain":[1]},"all","delta",(20,100),"east-west",2)
        p={z["model"]:z for z in rows if z["fold"]=="pooled"}
        self.assertEqual(p["full"]["test_n"],len(y))
        self.assertEqual(p["drop terrain"]["test_n"],len(y))
        self.assertGreater(p["drop terrain"]["rmse_change_vs_full"],0)
    def test_precip_complete_or_missing(self):
        rows=[{"date":d,"cell":c,"precipitation_mm":"2"} for d in sorted(dates(2023,"Q3")) for c in ("a","b")]
        self.assertEqual(precipitation(rows,2023,"Q3",{"a","b"})["mm"],184)
        self.assertIsNone(precipitation(rows[:-1],2023,"Q3",{"a","b"})["mm"])
        self.assertIsNone(precipitation(rows+[rows[0]],2023,"Q3",{"a","b"})["mm"])
    def test_gauge_never_mix_series(self):
        rows=[{"date":d,"location":"a","parameter":"00060","statistic":"00003","series":s,"value":v,"unit":"ft3/s","approval":"Approved","qualifier":""} for d in dates(2023,"Q3") for s,v in (("s1","1"),("s2","9"))]
        out=hydrology(rows,2023,"Q3")
        self.assertEqual(sorted(a["median"] for a in out.values()),[1,9])
        rows[0]["approval"]="Provisional"
        self.assertTrue(any(a["median"] is None for a in hydrology(rows,2023,"Q3").values()))

if __name__=="__main__":unittest.main()
