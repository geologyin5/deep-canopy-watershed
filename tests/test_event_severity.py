import unittest
import numpy as np
from scripts.event_severity import parse,summarize,baseline_mean,severity_features,HOURLY,day_list,quarter_window

class SeverityTests(unittest.TestCase):
    def test_complete_hourly_and_freezing(self):
        c=[{"id":"29.5000,-95.2500","latitude":29.5,"longitude":-95.25}]
        times=[f"2021-02-15T{h:02}:00" for h in range(24)]
        values={"temperature_2m":[-2]*12+[3]*12,"precipitation":[1]*24,"wind_speed_10m":[4]*24,"wind_gusts_10m":[8]*24}
        doc={"latitude":29.5,"longitude":-95.25,"utc_offset_seconds":0,"hourly_units":HOURLY,"hourly":{"time":times,**values}}
        _,d=parse(doc,c,"2021-02-15","2021-02-15","hourly")
        r=summarize(d[c[0]["id"]]);self.assertEqual(r["rain_mm"],24);self.assertEqual(r["hours_at_or_below_0c"],12);self.assertEqual(r["max_hourly_gust_ms"],8)
        doc["hourly"]["time"]=times[:-1]
        with self.assertRaises(ValueError):parse(doc,c,"2021-02-15","2021-02-15","hourly")
    def test_missing_not_zero(self):
        v={k:np.ones(24) for k in HOURLY}
        v["precipitation"][0]=np.nan
        r=summarize(v);self.assertIsNone(r["rain_mm"]);self.assertIsNone(r["max_daily_rain_mm"])
    def test_reference_no_held_year(self):
        rows=[{"year":y,"quarter":3,"cell":"a","rain_mm":100 if y!=2017 else 1000,"mean_daily_max_c":30} for y in range(1991,2021)]
        mean=baseline_mean({"rows":rows},3,"a",[2017])
        self.assertEqual(mean["rain_mm"],100);self.assertNotIn(2017,mean["years"])
        self.assertIsNone(baseline_mean({"rows":rows[:-1]},3,"a"))
    def test_season_and_leap_day(self):
        self.assertEqual(len(day_list(*quarter_window(2020,1))),91)
        self.assertEqual(len(day_list(*quarter_window(2011,3))),92)
if __name__=="__main__":unittest.main()
