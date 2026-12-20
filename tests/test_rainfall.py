import datetime as dt
import tempfile
import unittest
from pathlib import Path
from scripts.collect_rainfall import validate,parse_payload,missing_ranges,load_archive,save_archive

class RainfallTests(unittest.TestCase):
    def test_zero_is_valid(self):self.assertEqual(validate("2025-01-01",0),("2025-01-01",0.0))
    def test_missing_is_not_zero(self):
        self.assertEqual(parse_payload({"daily":{"time":["2025-01-01","2025-01-02"],"precipitation_sum":[None,0]}}),{"2025-01-02":0.0})
    def test_invalid_values(self):
        for bad in [-1,float("nan"),float("inf"),None,"0",True]:
            self.assertIsNone(validate("2025-01-01",bad))
    def test_mismatched_arrays(self):
        with self.assertRaises(ValueError):parse_payload({"daily":{"time":["2025-01-01"],"precipitation_sum":[]}})
    def test_ranges(self):
        start=dt.date(2025,1,1)
        self.assertEqual(list(missing_ranges({"2025-01-02":0.0},start,dt.date(2025,1,4))),[(start,start),(dt.date(2025,1,3),dt.date(2025,1,4))])
    def test_csv_roundtrip(self):
        import scripts.collect_rainfall as m
        with tempfile.TemporaryDirectory() as folder:
            old_csv,old_meta=m.CSV_PATH,m.META_PATH
            try:
                m.CSV_PATH=Path(folder)/"daily.csv";m.META_PATH=Path(folder)/"metadata.json"
                save_archive({"2025-01-02":1.2,"2025-01-01":0.0},dt.date(2025,1,15))
                self.assertEqual(load_archive(),{"2025-01-01":0.0,"2025-01-02":1.2})
            finally:m.CSV_PATH,m.META_PATH=old_csv,old_meta

if __name__=="__main__":unittest.main()
