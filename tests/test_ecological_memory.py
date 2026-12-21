import unittest
import numpy as np
from scripts.ecological_memory import prior_events,prior_features,bins

def event(y,q=3):
    return {"id":str(y),"quarter":f"{y}-Q{q}"}

class MemoryTests(unittest.TestCase):
    def test_nonoverlap_and_season(self):
        events=[event(2008),event(2011),event(2017),event(2021,1),event(2023),event(2024)]
        self.assertEqual([e["id"] for e in prior_events(event(2024),events)],["2008","2011","2017"])
        self.assertEqual([e["id"] for e in prior_events(event(2011),events)],["2008"])
        self.assertEqual(prior_events(event(2021,1),events),[])
        self.assertEqual(prior_events(event(2010),events),[])
    def test_burden_missing_and_recovery(self):
        a=np.array([[.75,.75,.25],[.50,.50,.50],[.625,np.nan,.50]])
        b=np.array([[.50,.50,.50],[.625,.25,.25],[.75,.25,.375]])
        r=prior_features([a,b])
        np.testing.assert_allclose(r["burden"],[.25,np.nan,.25],equal_nan=True)
        np.testing.assert_allclose(r["persistent deficit"],[.125,np.nan,.125],equal_nan=True)
        np.testing.assert_allclose(r["count 0.05"],[1,np.nan,1],equal_nan=True)
        np.testing.assert_allclose(r["count 0.10"],[1,np.nan,1],equal_nan=True)
    def test_bins_exactly_once(self):
        values=np.array([0,.02,.05,.10,.15,.30,np.nan])
        np.testing.assert_array_equal(sum(v.astype(int) for v in bins(values).values()),[1,1,1,1,1,1,0])
    def test_empty_history_not_zero(self):
        with self.assertRaises(ValueError):prior_features([])
