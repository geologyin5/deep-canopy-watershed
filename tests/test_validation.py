import csv
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scripts.build_validation import collect_field,local_stats,holdout,spearman,verified,sha,build,ROOT

class ValidationTests(unittest.TestCase):
    def test_screen_exact_units_and_daily_dedup(self):
        keys=["ActivityStartDate","MonitoringLocationIdentifier","CharacteristicName","ResultSampleFractionText","ResultMeasure/MeasureUnitCode","ResultStatusIdentifier","ResultDetectionConditionText","MeasureQualifierCode","ResultMeasureValue","ResultValueTypeName","ActivityMediaName","ActivityIdentifier"]
        row=["2023-07-01","s","Oxygen","Dissolved","mg/L","Final","","","4","Actual","Other","a"]
        altered=lambda i,v:[v if j==i else x for j,x in enumerate(row)]
        rows=[row,row,altered(8,"6"),altered(4,"ug/L"),altered(6,"Not detected"),altered(7,"J"),altered(0,"2023-10-01"),["2023-07-02",*row[1:8],"9",*row[9:]]]
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"field.csv"
            with p.open("w",newline="") as f:
                w=csv.writer(f);w.writerow(keys);w.writerows(rows)
            v,c=collect_field(p,[{"id":"oxygen","characteristic":"Oxygen","fraction":"Dissolved","unit":"mg/L"}],{"s"},{"2023-Q3"})
        self.assertEqual(len(v),1);self.assertEqual(v[0]["field_days"],2)
        self.assertEqual(v[0]["value"],7);self.assertEqual(c["exact_duplicates"],1)
        self.assertEqual(c["excluded_quality_or_value"],2)
    def test_land_mask_and_coverage(self):
        a={"ndvi":np.array([.2,.4,.8,np.nan]),"nbr":np.array([.1,.3,.5,np.nan]),"water":np.array([0,0,1,np.nan]),"cdr":np.array([.5,np.nan,.9,np.nan])}
        z=np.ones(4,bool)
        o=local_stats(a,z,2,.5,.5)
        self.assertAlmostEqual(o["ndvi"],.3)
        self.assertEqual(o["land_n"],2);self.assertEqual(o["observed_n"],3)
        self.assertIsNone(o["cdr"]);self.assertIsNone(local_stats(a,z,3,.5,.5)["ndvi"])
    def test_no_false_correlation(self):
        self.assertAlmostEqual(spearman([1,2,3],[3,2,1]),-1)
        self.assertIsNone(spearman([1,1],[2,3]))
    def test_temporal_gate_and_models(self):
        cfg={"minimum_train_years":3,"minimum_train_rows":30,"minimum_test_rows":10,"minimum_stations":5,"min_model_field_dates":2}
        rr=[]
        for year in range(2020,2024):
            for station in range(12):
                x=station/20; n=(station%3)/5
                rr.append({"station":str(station),"quarter":f"{year}-Q3","value":3+2*x+n,"ndvi":x,"nbr":n,"cdr":None,"radius_m":1000,"field_days":2})
        r=holdout(rr,cfg)
        self.assertEqual(r["status"],"held_out_evaluation");self.assertEqual(r["test_year"],2023)
        self.assertEqual(r["train_rows"],36);self.assertLess(r["models"]["spectral"]["mae"],1e-10)
        self.assertEqual(holdout(rr[:12],cfg)["status"],"insufficient_data")
        self.assertEqual(holdout(rr,cfg,True)["status"],"insufficient_data")
    def test_spatial_split_disjoint(self):
        cfg={"minimum_train_years":3,"minimum_train_rows":30,"minimum_test_rows":10,"minimum_stations":5,"min_model_field_dates":2,"spatial_block_m":5000}
        stations={str(i):{"x":i*10000,"y":0} for i in range(60)}
        rows=[{"station":sid,"quarter":f"{year}-Q3","value":1+i/100,"ndvi":i/100,"nbr":(i%3)/3,"cdr":None,"radius_m":1000,"field_days":2} for year in range(2020,2024) for i,sid in enumerate(stations)]
        r=holdout(rows,cfg,False,stations,"space")
        self.assertEqual(r["status"],"held_out_evaluation")
        self.assertFalse(set(r["train_station_ids"]) & set(r["evaluated_test_station_ids"]))
        for a in r["train_station_ids"]:
            for b in r["evaluated_test_station_ids"]:
                self.assertGreater(abs(stations[a]["x"]-stations[b]["x"]),2000)
    def test_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"a";p.write_text("test")
            self.assertEqual(verified(Path(tmp),"a",sha(p)),p)
            with self.assertRaises(ValueError):verified(Path(tmp),"a","bad")
    def test_live_archive_when_present(self):
        cfg=json.loads((ROOT/"config/validation.json").read_text());d=build(ROOT,cfg)
        if d["status"]!="ready":self.skipTest("No overlapping archived data")
        self.assertTrue(d["sources"]["satellite_period_sha256"])
        self.assertTrue(all(r["field_days"]>=1 for r in d["rows"]))
        self.assertTrue(all(r["ndvi"] is None or r["land_n"]>=cfg["min_land_samples"] for r in d["rows"]))
        self.assertEqual(len(d["rows"]),len({(r["station"],r["quarter"],r["outcome"],r["media"],r["radius_m"]) for r in d["rows"]}))
        self.assertTrue(all(r["cdr"] is None or int(r["quarter"][:4])>d["baseline"]["end"] for r in d["rows"]))
