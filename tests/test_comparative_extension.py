import unittest
import numpy as np
from scripts.comparative_extension import type_features,pair_candidates
class ComparativeExtensionTests(unittest.TestCase):
    def test_separated_types(self):
        prior=[{"id":"ike-2008"},{"id":"drought-2011"}]
        a=np.array([[.75,.75],[.5,.5],[.625,np.nan]])
        b=np.array([[.75,.75],[.625,.625],[.75,.75]])
        f=type_features(prior,[a,b],[10,5],None)
        np.testing.assert_allclose(f[0],[.25,np.nan],equal_nan=True)
        np.testing.assert_allclose(f[3],[.125,.125])
        with self.assertRaises(ValueError):type_features(prior[:1],[a],[10],None)
    def test_pair_full_footprint_and_date(self):
        sample={"footprint":[[0,0],[1,0],[1,1],[0,1]],"status":"pending"}
        def item(id,date,bounds):
            return {"id":id,"properties":{"datetime":date+"T00:00:00Z"},"geometry":{"type":"Polygon","coordinates":[bounds]}}
        full=[[-1,-1],[2,-1],[2,2],[-1,2],[-1,-1]]
        partial=[[0,0],[.5,0],[.5,1],[0,1],[0,0]]
        pair_candidates([sample],[item("before","2016-08-01",full),item("bad","2017-09-01",partial),item("after","2018-08-01",full)])
        self.assertEqual(sample["before"]["id"],"before")
        self.assertEqual(sample["after"]["id"],"after")
        self.assertEqual(sample["season_offset_days"],1)
