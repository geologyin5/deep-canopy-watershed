import unittest
import numpy as np
from scripts.land_cover_service import plan_years, verify_values
from scripts.harvey_spatial import block_ids, paired_block_estimates, distance_label

class HarveySpatialTests(unittest.TestCase):
    def test_constant_paired_difference(self):
        shape=(40,40);m=np.ones(shape,dtype=bool);d=np.full(shape,.25)
        result=paired_block_estimates(m,block_ids(shape,10),[d],"constant",10,reps=100)
        self.assertEqual(result["blocks"],16)
        self.assertEqual(result["status"],"exploratory_interval")
        for key in ("mean","lower","upper"):self.assertAlmostEqual(result["estimates"][0][key],.25)
    def test_withhold_small_support(self):
        m=np.ones((2,2),dtype=bool)
        r=paired_block_estimates(m,block_ids(m.shape,10),[np.ones(m.shape)],"small",10)
        self.assertEqual(r["n"],4);self.assertIsNone(r["estimates"][0]["lower"])
        self.assertEqual(r["status"],"insufficient_blocks_or_centers")
    def test_empty(self):
        m=np.zeros((2,2),dtype=bool)
        self.assertEqual(paired_block_estimates(m,block_ids(m.shape,10),[np.ones(m.shape)],"empty",10)["status"],"no_samples")
    def test_schedule(self):
        self.assertEqual(plan_years({},3),[2017,2018,2023])
        self.assertEqual(plan_years({"2017":{}},2),[2018,2023])
        self.assertEqual(plan_years({"2018":{}},1,2018),[])
        with self.assertRaises(ValueError):plan_years({},1,2024)
    def test_invalid_land_cover(self):
        mask=np.ones((2,2),dtype=bool);g={"shape":[2,2]}
        with self.assertRaises(ValueError):verify_values(np.full((2,2),99,dtype=np.uint8),mask,g,{"11":"water"},4)
    def test_labels(self):
        self.assertEqual(distance_label(100,300),"100–<300 m")
        self.assertEqual(distance_label(1000,None),"≥1000 m")
