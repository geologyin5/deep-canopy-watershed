import unittest
import numpy as np
from scripts.response_maps import classify,group_metrics,dominant,summary

class ResponseMapTests(unittest.TestCase):
    def test_four_classes_and_missing(self):
        r=np.array([.99,.8,.99,.8,np.nan,.8])
        pre=np.array([.7,.7,.7,.7,.7,np.nan])
        post=np.array([.68,.68,.6,.6,.6,.6])
        np.testing.assert_allclose(classify(r,pre,post),[1,2,3,4,np.nan,np.nan],equal_nan=True)
    def test_group_max_once_and_missing(self):
        pre=np.array([.8,.8,.8]);r=np.array([.99,.85,np.nan]);end=np.array([.79,.6,.7])
        events={"a":(r,pre,np.array([.7,.7,.7]),end),"b":(r,pre,np.array([.6,.5,.6]),end),"c":(np.array([.8,.99,.99]),pre,np.array([.7,.75,.7]),pre)}
        m=group_metrics(events,[["a","b"],["c"]])
        np.testing.assert_allclose(m["high_groups"],[1,1,np.nan],equal_nan=True)
        np.testing.assert_allclose(m["deficit_groups"],[0,1,np.nan],equal_nan=True)
        np.testing.assert_allclose(m["group_loss"],[.3,.35,np.nan],equal_nan=True)
    def test_zero_is_valid_and_ties_not_arbitrary(self):
        self.assertEqual(dominant(np.array([0,0,1])),(0,3,2/3))
        self.assertEqual(dominant(np.array([0,1])),(None,2,.5))
        self.assertEqual(summary(np.array([0.,np.nan])),{"n":1,"counts":{"0":1}})
