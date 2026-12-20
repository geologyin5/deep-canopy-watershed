import datetime as dt
import hashlib
import json
from pathlib import Path
import unittest
from unittest.mock import patch
from scripts import collect_watershed as w

class WatershedTests(unittest.TestCase):
    def setUp(self):
        self.geometry={"type":"Polygon","coordinates":[[[0,0],[5,0],[5,5],[0,5],[0,0]],[[1,1],[2,1],[2,2],[1,2],[1,1]]]}
    def test_point_in_polygon_and_hole(self):
        self.assertTrue(w.contains(self.geometry,3,3))
        self.assertFalse(w.contains(self.geometry,1.5,1.5))
        self.assertFalse(w.contains(self.geometry,6,5))
        self.assertTrue(w.contains(self.geometry,0,3))
    def test_bounds(self):
        self.assertEqual(w.bounds(self.geometry),[0,0,5,5])
    def test_station_filter(self):
        config={"wqp_base":"https://example.invalid","provider":"STORET","priority_station_ids":["A"]}
        raw="MonitoringLocationIdentifier,MonitoringLocationName,LatitudeMeasure,LongitudeMeasure,MonitoringLocationTypeName,ProviderName\nA,A,3,3,River/Stream,STORET\nB,B,3,3,Well,STORET\nC,C,7,7,River/Stream,STORET\n"
        with patch.object(w,"get",return_value=raw):
            geo,_=w.discover(config,self.geometry)
        self.assertEqual(len(geo["features"]),1)
        self.assertTrue(geo["features"][0]["properties"]["plan_priority"])
    def test_csv_contract(self):
        with self.assertRaises(ValueError): w.csv_data("bad,header\na,b",w.RESULT_FIELDS)
        self.assertEqual(w.csv_data(None,w.RESULT_FIELDS),([],[]))
    def test_group_no_unit_merging(self):
        base={"MonitoringLocationIdentifier":"A","CharacteristicName":"Oxygen","ResultSampleFractionText":"Dissolved"}
        rows=[dict(base,**{"ResultMeasure/MeasureUnitCode":unit}) for unit in ["mg/L","mg/L","ug/L"]]
        self.assertEqual(sorted(g["records"] for g in w.summarize(rows)),[1,2])
    def test_archive_integrity(self):
        root=Path(__file__).resolve().parents[1]/"data/watersheds/clear-creek"
        manifest=json.loads((root/"manifest.json").read_text())
        stations=json.loads((root/"stations.geojson").read_text())["features"]
        boundary=json.loads((root/"boundary.geojson").read_text())["features"][0]
        self.assertEqual(boundary["properties"]["huc10"],manifest["huc10"])
        self.assertEqual(len(stations),manifest["station_count"])
        self.assertEqual(sorted(f["properties"]["MonitoringLocationIdentifier"] for f in stations if f["properties"]["plan_priority"]),manifest["priority_station_ids"])
        self.assertTrue(all(w.contains(boundary["geometry"],*f["geometry"]["coordinates"]) for f in stations))
        for y, entry in manifest["years"].items():
            data=(root/entry["file"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(),entry["sha256"])
            _,rows=w.csv_data(data.decode(),w.RESULT_FIELDS)
            self.assertEqual(len(rows),entry["records"])
            self.assertTrue(all(r["MonitoringLocationIdentifier"] in manifest["priority_station_ids"] and r["ActivityStartDate"][:4]==y for r in rows))
if __name__=="__main__":unittest.main()
