import unittest
import tempfile
import json
from pathlib import Path
from datetime import date
import numpy as np
from rasterio.io import MemoryFile
from rasterio.transform import from_origin
from scripts.landscape_research import config,plan,read_native,transition,event_compare,polygons,groups,build,ROOT,event_record
from scripts.collect_satellite import plan_periods,digest

class LandscapeTests(unittest.TestCase):
    def test_plan_pinned_and_bounded(self):
        c=config()
        self.assertEqual(plan(c,{},2),[2023,1990])
        self.assertEqual(plan(c,{"2023":{}},1),[1990])
        with self.assertRaises(ValueError):plan(c,{},1,2025)
        with self.assertRaises(ValueError):plan(c,{},5)
    def test_native_categorical(self):
        a=from_origin(0,60,30,30); m=np.array([[True,True],[False,True]])
        with MemoryFile() as f:
            with f.open(driver="GTiff",height=2,width=2,count=1,dtype="uint8",crs="EPSG:32615",transform=a,nodata=0) as ds:
                ds.write(np.array([[41,90],[21,0]],dtype="uint8"),1)
                v=read_native(ds,{"epsg":32615},a,m,config()["land_cover"]["classes"])
                np.testing.assert_array_equal(v,[[41,90],[0,0]])
                ds.write(np.array([[41,99],[21,0]],dtype="uint8"),1)
                with self.assertRaises(ValueError):read_native(ds,{"epsg":32615},a,m,config()["land_cover"]["classes"])
    def test_common_class_transition(self):
        a=np.array([[41,41,0],[90,21,71]]); b=np.array([[41,21,41],[0,21,90]])
        t=transition(a,b,config()["land_cover"])
        self.assertEqual((t["n"],t["changed"]),(4,2))
        self.assertEqual(t["pairs"]["41>21"],1)
        self.assertEqual(int(groups(a,config()["land_cover"])["forest"].sum()),2)
    def test_map_ties_and_nodata(self):
        a=from_origin(0,240,120,120); mask=np.ones((2,2),bool)
        p=polygons(a,lambda x,y:(x,y),mask,np.array([[41,90],[0,0]]),2)["features"][0]["properties"]
        self.assertEqual(p,{"code":None,"n":2,"dominant_fraction":0.5})
        self.assertEqual(polygons(a,lambda x,y:(x,y),mask,np.zeros((2,2)),2)["features"],[])
    def test_event_pair_support(self):
        def d():return {"ndvi":np.ones(5),"nbr":np.ones(5),"water":np.zeros(5),"all":np.ones(5,dtype=bool)}
        a,b,c=d(),d(),d();a["ndvi"][1]=np.nan;b["water"][2]=1;c["nbr"][3]=np.nan;c["all"][4]=False
        np.testing.assert_array_equal(event_compare([a,b,c]),[True,False,False,False,False])
    def test_baseline_still_prioritized(self):
        c={"first_year":1984,"baseline_start":1990,"baseline_end":2013}
        existing={"2026-Q3":{}}
        self.assertEqual(plan_periods(c,date(2026,12,19),existing,1,event_periods=["2017-Q3"]),["1990-Q1"])
        for y in range(1990,2014):
            for q in range(1,5):existing[f"{y}-Q{q}"]={}
        self.assertEqual(plan_periods(c,date(2026,12,19),existing,1,field_years=["2014"],event_periods=["2017-Q3"]),["2017-Q3"])
    def test_event_three_period_map_and_exact_support(self):
        cfg=config(); event=cfg["events"][0]
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); shape=(2,2)
            sm={"grid":{"shape":list(shape)},"config":{"weights":[.6,.4]},"periods":{}}
            lm={"grid":{"shape":list(shape)},"years":{}}
            for period,ndvi in [("2007-Q3",.6),("2008-Q3",.3),("2009-Q3",.5)]:
                p=root/(period+".npz"); n=np.full(shape,ndvi); b=n.copy(); w=np.zeros(shape)
                if period=="2008-Q3":w[0,1]=1
                np.savez_compressed(p,ndvi=n,nbr=b,water=w,all=np.ones(shape,dtype=bool))
                sm["periods"][period]={"archive":p.name,"sha256":digest(p),"status":"sampled"}
            p=root/"2007.npz";np.savez_compressed(p,land_cover=np.array([[41,41],[90,90]],np.uint8))
            lm["years"]["2007"]={"archive":p.name,"sha256":digest(p)}
            r=event_record(event,root,sm,root,lm,cfg["land_cover"],{"evaluation_first_year":2014},root,from_origin(0,240,120,120),lambda x,y:(x,y))
            self.assertEqual(r["status"],"ready")
            row=next(x for x in r["rows"] if x["group"]=="forest" and x["metric"]=="score")
            self.assertEqual(row["n"],1);self.assertAlmostEqual(row["event_minus_pre"],-.3)
            data=json.loads((root/r["map"]).read_text());self.assertEqual(data["features"][0]["properties"]["score"]["n"],3)
            self.assertFalse(any(x["metric"].startswith("cdr:") for x in r["rows"]))
    def test_real_build_no_fabrication(self):
        with tempfile.TemporaryDirectory() as tmp:
            r=build(ROOT,config(),Path(tmp))
            self.assertEqual({e["id"] for e in r["events"]}, {"ike-2008","drought-2011","harvey-2017","freeze-2021","drought-2023","beryl-2024"})
            self.assertEqual(len(r["events"]),len(config()["events"]))
            for e in r["events"]:
                if len(e["available"])!=3:self.assertEqual(e["rows"],[])
            self.assertTrue((Path(tmp)/"report.json").is_file())
