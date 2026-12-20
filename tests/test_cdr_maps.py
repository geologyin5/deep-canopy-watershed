import hashlib
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
import rasterio
from scripts.cdr_maps import changes,make_features,write_raster,build,NODATA,ROOT
from scripts.reference_study import reference_config

class CdrMapTests(unittest.TestCase):
    grid={"shape":[2,3],"transform":[120,0,257520,0,-120,3288000],"epsg":32615}
    def test_paired_change_no_imputation(self):
        a=np.array([[.7,.4,np.nan],[.2,.6,.9]]);b=np.array([[.5,np.nan,.2],[.3,.6,.9]])
        z=changes({"ref":a},{"ref":b})["ref"]
        np.testing.assert_allclose(z,[[.2,np.nan,np.nan],[-.1,0,0]],equal_nan=True,atol=1e-12)
    def test_block_means_and_support(self):
        z=np.array([[True,True,False],[True,True,True]])
        a=np.array([[.8,.4,np.nan],[.2,np.nan,.9]])
        b=np.array([[.6,.2,np.nan],[.2,np.nan,.7]])
        d=changes({"x":a},{"x":b})
        f=make_features(self.grid,z,{"x":a},{"x":a,"y":b},d,{},block=2)
        self.assertEqual(len(f["features"]),2)
        p=f["features"][0]["properties"]
        self.assertEqual(p["candidate_n"],4);self.assertEqual(p["common_x_n"],3)
        self.assertAlmostEqual(p["common_x_r"],(0.8+.4+.2)/3)
        self.assertAlmostEqual(p["common_x_r"]-p["common_y_r"],(.2+.2)/3)
        self.assertAlmostEqual(p["individual_x_change"],(.2+.2)/3)
        ring=f["features"][0]["geometry"]["coordinates"][0]
        self.assertEqual(ring[0],ring[-1]);self.assertGreater(sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(ring,ring[1:])),0)
        self.assertEqual(make_features(self.grid,z,{}, {},{}, {})["features"],[])
    def test_geotiff_is_native_grid_and_nodata(self):
        a=np.array([[.8,.4,np.nan],[.2,np.nan,.9]])
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"test.tif"
            bands=write_raster(path,self.grid,{"x":a},{"x":a},{},{}, "2023-Q3",None,"hash")
            self.assertEqual(len(bands),2)
            with rasterio.open(path) as src:
                self.assertEqual(src.crs.to_epsg(),32615)
                self.assertEqual(src.shape,(2,3))
                self.assertEqual(list(src.transform)[:6],self.grid["transform"])
                self.assertEqual(src.nodata,NODATA)
                self.assertEqual(src.descriptions,("individual_x_R","common_x_R"))
                self.assertEqual(src.read(1)[0,2],NODATA)
                self.assertAlmostEqual(float(src.read(1)[0,0]),.8)
    def test_full_synthetic_archived_quarters(self):
        # Tiny temporary synthetic fixture; never published as observations.
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);sat=root/"data/satellite/clear-creek";sat.mkdir(parents=True)
            periods={}
            for year in [*range(1990,2014),2020,2023]:
                p=f"{year}-Q3";path=sat/(p+".npz")
                v=.6 if year<2014 else (.3 if year==2020 else .45)
                a=np.full((2,3),v);m=np.ones((2,3),bool);water=np.zeros((2,3))
                if year==2023:water[0,2]=1
                np.savez(path,ndvi=a,nbr=a,all=m,water=water)
                periods[p]={"status":"sampled","archive":path.name,"sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
            (sat/"manifest.json").write_text(json.dumps({"grid":self.grid,"config":{"weights":[.6,.4],"baseline_ndvi_min":.3},"periods":periods}))
            out=root/"derived";d=build(root,reference_config(),out)
            self.assertEqual(set(d["periods"]),{"2020-Q3","2023-Q3"})
            latest=d["periods"]["2023-Q3"]
            self.assertEqual(latest["previous"],"2020-Q3");self.assertEqual(latest["status"],"ready")
            self.assertEqual(latest["common"]["baseline"]["n"],5)
            self.assertEqual(latest["common"]["baseline"]["change_n"],5)
            data=json.loads((out/latest["map"]).read_text())
            prop=data["features"][0]["properties"]
            self.assertAlmostEqual(prop["common_baseline_r"],.75)
            self.assertAlmostEqual(prop["common_baseline_change"],.25)
            self.assertTrue((out/latest["raster"]).exists())
            # Missing earliest reference makes the individual and common comparison unavailable.
            del periods["1990-Q3"]
            (sat/"manifest.json").write_text(json.dumps({"grid":self.grid,"config":{"weights":[.6,.4],"baseline_ndvi_min":.3},"periods":periods}))
            d=build(root,reference_config(),out)
            self.assertFalse(d["periods"]["2023-Q3"]["common"])
            self.assertEqual(d["periods"]["2023-Q3"]["status"],"waiting_for_reference")
            self.assertFalse((out/"2023-Q3.tif").exists())
    def test_actual_archive_missing_results_are_not_mapped(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp);r=build(ROOT,reference_config(),out)
            for p,e in r["periods"].items():
                self.assertGreaterEqual(int(p[:4]),2014)
                if e["status"]!="ready":
                    self.assertNotIn("map",e);self.assertFalse((out/(p+".geojson")).exists())
