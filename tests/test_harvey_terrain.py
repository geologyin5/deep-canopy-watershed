import unittest
import numpy as np
from rasterio.transform import from_origin
from scripts.harvey_terrain import gradients, sample_dem, history_stats, bin_masks, dem_query

class TerrainTests(unittest.TestCase):
    def test_planar_slope(self):
        z=np.tile(np.arange(5,dtype=float)*30,(5,1))
        self.assertAlmostEqual(float(gradients(z)[2,2]),45)
        self.assertTrue(np.isnan(gradients(z)[0,0]))
        z[2,1]=np.nan
        self.assertTrue(np.isnan(gradients(z)[2,2]))
    def test_samples_bounds(self):
        a=from_origin(0,90,30,30)
        v=sample_dem(np.arange(9).reshape(3,3),a,[15,45,-10],[75,45,75])
        np.testing.assert_allclose(v[:2],[0,4])
        self.assertTrue(np.isnan(v[2]))
    def test_historical_missing(self):
        h={f"{y}-Q3":np.array([[float(y-1990),np.nan]]) for y in range(1990,1995)}
        n,m,s,changes=history_stats(h,(1,2))
        self.assertEqual(n.tolist(),[[5,0]])
        self.assertAlmostEqual(m[0,0],2)
        self.assertAlmostEqual(s[0,0],np.std(np.arange(5),ddof=1))
        self.assertTrue(np.isnan(m[0,1]))
        self.assertEqual(len(changes),4)
        del h["1992-Q3"]
        self.assertTrue(np.isnan(history_stats(h,(1,2))[1][0,0]))
        self.assertEqual(len(history_stats(h,(1,2))[3]),2)
    def test_bins(self):
        x=np.array([-1,0,2,5,np.nan])
        counts=[int(mask.sum()) for _,mask in bin_masks(x,(-np.inf,0,2,5,np.inf))]
        self.assertEqual(counts,[1,1,1,1])
    def test_export_lattice(self):
        url,a,dims=dem_query(from_origin(120,120,120,120),np.ones((2,3),bool),32615)
        self.assertIn("pixelType=F32",url)
        r,c=np.nonzero(np.ones((2,3),bool))
        x=120+120*(c+.5); y=120-120*(r+.5)
        rr,cc=__import__("rasterio").transform.rowcol(a,x,y)
        xx,yy=__import__("rasterio").transform.xy(a,rr,cc)
        np.testing.assert_allclose(xx,x);np.testing.assert_allclose(yy,y)

if __name__=="__main__":unittest.main()
