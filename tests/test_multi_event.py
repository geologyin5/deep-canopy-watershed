import unittest
import numpy as np
from scripts.multi_event import periods,plan_events,prior_cover_year,plan_cover,allowed_refs,compare_rows

class MultiEventTests(unittest.TestCase):
    def test_periods_and_overlap(self):
        e=[{"quarter":"2023-Q3"},{"quarter":"2024-Q3"},{"quarter":"2021-Q1"}]
        self.assertEqual(periods(e[0]),["2022-Q3","2023-Q3","2024-Q3"])
        self.assertEqual(plan_events(e,{"2022-Q3":{},"2023-Q3":{}},6),["2024-Q3","2025-Q3","2020-Q1","2021-Q1","2022-Q1"])
        self.assertEqual(plan_events(e,{},0),[])
    def test_no_event_leakage_into_reference(self):
        rc={"windows":[{"id":"early","end":1994},{"id":"overlap","end":2013}]}
        self.assertEqual(list(allowed_refs({"early":1,"overlap":2},rc,2007)),["early"])
        self.assertEqual(list(allowed_refs({"early":1,"overlap":2},rc,2013)),["early"])
    def test_pre_event_class_priority(self):
        e=[{"quarter":"2017-Q3"},{"quarter":"2008-Q3"},{"quarter":"2011-Q3"},{"quarter":"2024-Q3"}]
        self.assertEqual(prior_cover_year(e[0]),2016)
        self.assertEqual(plan_cover(e,{"2007":{}},2),[2010,2023])
    def test_common_contrasts(self):
        a=np.array([[1.,2.],[3.,4.]])
        b=a-1;c=a+.5;c[0,0]=np.nan
        rows=compare_rows("test","pair","all",np.ones(a.shape,bool),{"score":[a,b,c]},np.arange(4).reshape(a.shape))
        d={r["contrast"]:r for r in rows}
        self.assertEqual(d["event minus pre"]["n"],3)
        self.assertAlmostEqual(d["event minus pre"]["mean"],-1)
        self.assertAlmostEqual(d["following minus event"]["mean"],1.5)
        self.assertIsNone(d["event minus pre"]["lower"])
if __name__=="__main__":unittest.main()
