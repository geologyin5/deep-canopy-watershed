import csv,datetime as dt,hashlib,json,unittest
from pathlib import Path
from scripts.collect_environment import rain_parse,sample_points
class EnvironmentTests(unittest.TestCase):
    def test_distinct_returned_cells_and_null(self):
        def loc(i):
            return {"location_id":i,"latitude":29.5,"longitude":-95.25,"timezone":"America/Chicago","daily_units":{"precipitation_sum":"mm"},"daily":{"time":["2023-01-01","2023-01-02"],"precipitation_sum":[0,None]}}
        rows,cells=rain_parse([loc(0),loc(1)],[(-95.3,29.5),(-95.2,29.5)],dt.date(2023,1,1),dt.date(2023,1,2),"America/Chicago")
        self.assertEqual(len(cells),1);self.assertEqual(len(rows),1);self.assertEqual(rows[0]["precipitation_mm"],0)
    def test_grid(self):
        g={"type":"Polygon","coordinates":[[[0,0],[.2,0],[.2,.2],[0,.2],[0,0]]]}
        self.assertEqual(len(sample_points(g,.1)),9)
    def test_live_archive(self):
        root=Path(__file__).resolve().parents[1]/"data/environment/clear-creek"
        m=json.loads((root/"manifest.json").read_text())
        for year,e in m["years"].items():
            for kind in ["hydrology","rainfall"]:
                item=e[kind];data=(root/item["file"]).read_bytes();self.assertEqual(hashlib.sha256(data).hexdigest(),item["sha256"])
                rows=list(csv.DictReader(data.decode().splitlines()));self.assertEqual(len(rows),item["records"]);self.assertTrue(all(r["date"].startswith(year) for r in rows))
                if kind=="hydrology":self.assertTrue(all(r["location"] in m["configuration"]["usgs_gauges"] and r["statistic"]=="00003" for r in rows))
                else:self.assertTrue(all(r["cell"] in {c["id"] for c in m["rain_cells"]} and float(r["precipitation_mm"])>=0 for r in rows))
