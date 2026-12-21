import unittest
import numpy as np
from scripts.harvey_review import ranks,spearman,validate_export,SCHEMA

class HarveyReviewTests(unittest.TestCase):
    def test_tied_ranks(self):
        np.testing.assert_allclose(ranks([2,1,2,3]),[1.5,0,1.5,3])
        self.assertAlmostEqual(spearman([0,1,1,2,3],[0,1,1,2,3]),1)
        self.assertIsNone(spearman([0,0,0,0,0],[1,2,3,4,5]))
    def test_review_evidence_guard(self):
        man={"roster_sha256":"r","samples":[{"id":"H001","status":"ready","evidence_id":"a"},{"id":"H002","status":"pending"}]}
        row={"id":"H001","evidence_id":"a","label":"minor","confidence":"medium"}
        export={"schema":SCHEMA,"roster_sha256":"r","labels":[row]}
        self.assertEqual(validate_export(export,man),[row])
        for bad in [{"evidence_id":"b"},{"id":"H002"},{"label":"invented"}]:
            with self.assertRaises(ValueError):validate_export({**export,"labels":[{**row,**bad}]},man)
        with self.assertRaises(ValueError):validate_export({**export,"labels":[row,row]},man)
