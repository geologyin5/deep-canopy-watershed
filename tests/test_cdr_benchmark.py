import unittest
import numpy as np
from scripts.brand_site import brand,OLD_MARK,NEW_MARK
from scripts.cdr_benchmark import make_features,compare,RAW,FULL

class BenchmarkTests(unittest.TestCase):
    def test_brand_idempotent(self):
        s='<title>Research | DeepCanopy Studio</title>'+OLD_MARK+'<a href="validation.html">Field evidence & validation</a>'
        b=brand(s,"research.html")
        self.assertIn(NEW_MARK,b);self.assertIn("comparative.html",b)
        self.assertEqual(b,brand(b,"research.html"))
    def test_features_no_future_predictors(self):
        def data(v):
            return {"all":np.ones((2,2),bool),"ndvi":np.full((2,2),v),"nbr":np.full((2,2),v),"water":np.zeros((2,2))}
        a,b,c=data(.8),data(.5),data(.6)
        ref=np.full((2,2),.7)
        out=make_features(a,b,c,ref,{"windows":[{"id":"ref_1990_1994"}]},[.6,.4])
        after=make_features(a,b,data(.9),ref,{"windows":[{"id":"ref_1990_1994"}]},[.6,.4])
        np.testing.assert_array_equal(out["x"],after["x"])
        self.assertFalse(np.array_equal(out["targets"]["spectral score"],after["targets"]["spectral score"]))
        self.assertAlmostEqual(out["x"][0,6],1)
        self.assertAlmostEqual(out["x"][0,7],.5/.7)
    def test_benchmark_matched_folds(self):
        r,c=np.indices((20,100));r=r.ravel();c=c.ravel()
        x=np.tile(c[:,None],(1,9)).astype(float);y=c*.01
        e={"id":"hold","x":x,"r":r,"c":c,"targets":{k:y for k in ("spectral score","NDVI","NBR")}}
        rows=compare([], [e],(20,100),"east-west",2,True)
        d={v["model"]:v for v in rows if v["target"]=="spectral score"}
        self.assertEqual(d[RAW]["n"],len(y));self.assertEqual(d[FULL]["n"],len(y))
        self.assertLess(d[FULL]["rmse"],d["training mean"]["rmse"])
if __name__=="__main__":unittest.main()
