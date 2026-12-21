import unittest
import numpy as np
from scripts.memory_transfer import decay_weight,eligible_priors,training_groups,memory_arrays,recovery_fields,cdr_bins
from scripts.event_validation import groups_of_events
from scripts.multi_event import periods

def event(y,q=3):
    return {"id":str(y),"quarter":f"{y}-Q{q}"}

class MemoryTransferTests(unittest.TestCase):
    def test_censor_removes_whole_triple(self):
        es=[event(y) for y in (2008,2011,2017,2023,2024)]
        self.assertEqual([e["id"] for e in eligible_priors(es[-1],es,{"2012-Q3"})],["2008","2017"])
        self.assertEqual([e["id"] for e in eligible_priors(es[-1],es,set(periods(es[2])))],["2008","2011"])
    def test_chronological_and_overlap(self):
        es=[event(y) for y in (2008,2011,2017,2023,2024)]
        gs=groups_of_events(es)
        held=next(g for g in gs if es[3] in g)
        self.assertEqual({e["id"] for e in held},{"2023","2024"})
        self.assertEqual({e["id"] for g in training_groups(gs,held,"chronological") for e in g},{"2008","2011","2017"})
        held=next(g for g in gs if es[1] in g)
        self.assertEqual({e["id"] for g in training_groups(gs,held,"chronological") for e in g},{"2008"})
    def test_decay_and_missing(self):
        self.assertEqual(decay_weight(10,5),.25)
        self.assertEqual(decay_weight(20,None),1.)
        a=np.array([[.75,.75],[.50,.50],[.625,np.nan]])
        b=np.array([[.50,.50],[.25,.25],[.50,.50]])
        burden,deficit,count=memory_arrays([a,b],[10,5],5)
        np.testing.assert_allclose(burden,[.1875,np.nan],equal_nan=True)
        np.testing.assert_allclose(deficit,[.03125,np.nan],equal_nan=True)
        np.testing.assert_allclose(count,[.75,np.nan],equal_nan=True)
    def test_recovery_is_conditional_and_unclipped(self):
        a=np.array([.75,.75,.50,.75]);b=np.array([.50,.50,.51,.50]);c=np.array([.875,.375,.75,np.nan])
        fields,frac,ok=recovery_fields(a,b,c)
        np.testing.assert_allclose(frac,[1.5,-.5,np.nan,np.nan],equal_nan=True)
        np.testing.assert_array_equal(ok,[True,True,False,False])
        np.testing.assert_allclose(fields["at or above pre fraction"],[1,0,1,np.nan],equal_nan=True)
    def test_bins(self):
        a=np.array([0,.79,.8,.95,.99,1,np.nan])
        np.testing.assert_array_equal(sum(b.astype(int) for b in cdr_bins(a).values()),[1,1,1,1,1,1,0])
