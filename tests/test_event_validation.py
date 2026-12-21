import unittest
import numpy as np
from scripts.event_validation import groups_of_events,placebo_plan,history_periods,fit_transfer,compare_placebos

class TransferTests(unittest.TestCase):
    def test_transitive_overlap(self):
        e=[{"id":"a","quarter":"2010-Q3"},{"id":"b","quarter":"2014-Q3"},{"id":"bridge","quarter":"2012-Q3"},{"id":"freeze","quarter":"2012-Q1"}]
        g=groups_of_events(e)
        self.assertEqual({frozenset(d["id"] for d in group) for group in g},{frozenset(("a","b","bridge")),frozenset(("freeze",))})
    def test_history_censor_and_pre_year_exclusion(self):
        p=history_periods(2017,3,{"1994-Q3","2008-Q3"})
        self.assertNotIn("1994-Q3",p);self.assertNotIn("2008-Q3",p)
        self.assertNotIn("2016-Q3",p);self.assertIn("2015-Q3",p)
    def test_placebo_calendar_exclusion(self):
        e=[{"id":"x","quarter":"1993-Q3"}]
        p=placebo_plan(e)
        self.assertNotIn(("1991-Q3","1992-Q3"),p)
        self.assertIn(("1991-Q1","1992-Q1"),p)
        self.assertIn(("1990-Q3","1991-Q3"),p)
    def test_transfer_no_target_training(self):
        r,c=np.indices((20,100));r=r.ravel();c=c.ravel()
        x=np.stack([r,c,c*.1,r*.1,c*0,r*.2,c*.2],axis=1)
        train=[{"id":"train","x":x,"y":0.01*c,"r":r,"c":c}]
        target={"id":"hold","x":x,"y":0.01*c,"r":r,"c":c}
        rows=fit_transfer(train,[target],(20,100),"east-west",2)
        pooled={z["model"]:z for z in rows if z["fold"]=="pooled"}
        self.assertEqual(pooled["full"]["test_n"],len(c))
        self.assertLess(pooled["full"]["rmse"],pooled["training mean"]["rmse"])
        self.assertTrue(all(z["train_n"]<len(c) for z in rows if z["fold"]!="pooled"))
        self.assertEqual(pooled["drop history"]["test_n"],pooled["full"]["test_n"])
    def test_placebo_common_mask(self):
        pairs=[{"id":"event","kind":"catalogued event","periods":["a","b"],"delta":np.array([[-.2,.1],[.05,.2]])},
               {"id":"control","kind":"placebo candidate","periods":["c","d"],"delta":np.array([[0.,np.nan],[-.2,.1]])}]
        rows,n=compare_placebos(pairs,np.arange(4).reshape(2,2),"Q3")
        self.assertEqual(n,3)
        r=next(d for d in rows if d["transition"]=="event" and d["metric"]=="fraction decline >=0.10")
        self.assertAlmostEqual(r["mean"],1/3)

if __name__=="__main__":unittest.main()
