import unittest
import numpy as np
from shapely.geometry import box
from scripts.collect_satellite import indices,resistance,grid,period_bounds,choose,sample_native
from rasterio.io import MemoryFile
from rasterio.transform import from_origin

class SatelliteTests(unittest.TestCase):
    def test_qa(self):
        r=np.array([10000]*5); n=np.array([18000]*5); s=np.array([13000]*5)
        d,b,w=indices(r,n,s,np.array([0,8,16,128,0]),np.array([0,0,0,0,1]))
        self.assertAlmostEqual(float(d[0]),(.295-.075)/(.295+.075),places=5)
        self.assertTrue(np.isnan(d[[1,2,4]]).all())
        self.assertEqual(w[3],1)
        self.assertEqual(w[0],0)
    def test_resistance(self):
        n=np.array([[.4,.1,.4]]); b=np.array([[.3,.1,.3]])
        base=np.repeat(n[None],12,axis=0); baseb=np.repeat(b[None],12,axis=0); base[0,0,2]=np.nan
        r=resistance(n/2,b/2,base,baseb,[.6,.4],12,.3)
        self.assertAlmostEqual(r[0,0],.5); self.assertTrue(np.isnan(r[0,1:]).all())
        self.assertEqual(resistance(n*2,b*2,base,baseb,[.6,.4],12,.3)[0,0],1)
    def test_grid(self):
        _,_,_,a,m=grid({"epsg":32615,"spacing_m":120},box(-95.3,29.5,-95.28,29.52))
        self.assertEqual(a.a,120);self.assertGreater(m.sum(),0)
    def test_native_qa_zero_preserved(self):
        a=from_origin(100,200,30,30)
        v=np.array([[0,1],[64,0]],dtype="uint16")
        with MemoryFile() as mem:
            with mem.open(driver="GTiff",height=2,width=2,count=1,dtype="uint16",crs="EPSG:32615",transform=a) as ds:
                ds.write(v,1)
                actual=sample_native(ds,{"epsg":32615},a,np.ones((2,2),dtype=bool))
        np.testing.assert_array_equal(actual,v)
    def test_period(self):
        self.assertEqual(period_bounds(2024,1)[1],"2024-03-31T23:59:59Z")
    def test_select(self):
        g=box(0,0,1,1)
        i=lambda name,c:{"id":name,"geometry":g.__geo_interface__,"properties":{"eo:cloud_cover":c}}
        self.assertEqual(choose([i("B",10),i("A",10),i("C",80)],g,2)[0]["id"],"A")
