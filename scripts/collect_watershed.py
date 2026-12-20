"""Source-preserving WBD and EPA Water Quality Portal pilot. No inferred measurements."""
import argparse
import csv
import datetime as dt
import hashlib
import io
import json
import math
import re
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError
from scripts.collect_rainfall import atomic_write

ROOT = Path(__file__).resolve().parents[1]
STATION_FIELDS = {"MonitoringLocationIdentifier", "MonitoringLocationName", "LatitudeMeasure", "LongitudeMeasure", "MonitoringLocationTypeName", "ProviderName"}
RESULT_FIELDS = {"MonitoringLocationIdentifier", "ActivityIdentifier", "ActivityStartDate", "CharacteristicName", "ResultMeasureValue", "ResultMeasure/MeasureUnitCode", "ResultSampleFractionText", "ResultDetectionConditionText", "MeasureQualifierCode", "ResultStatusIdentifier", "ActivityMediaName", "ProviderName"}
SURFACE = {"River/Stream", "Stream", "Lake, Reservoir, Impoundment", "Estuary", "Canal Drainage", "Canal", "Wetland", "Ocean"}
def url(base, params):
    return base + "?" + urlencode(params, doseq=True)
def get(address):
    for attempt in range(3):
        try:
            with urlopen(Request(address, headers={"User-Agent":"DeepCanopyWatershed/0.2","Accept":"*/*"}), timeout=90) as response:
                if response.status == 204:
                    return None
                data = response.read(50_000_001)
                if len(data) > 50_000_000:
                    raise ValueError("Response exceeded 50 MB; narrow the request")
                return data.decode("utf-8-sig")
        except (URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504):
                raise
            if attempt == 2:
                raise
            time.sleep(3 * (attempt+1))
def csv_data(text, required):
    if text is None:
        return [], []
    reader = csv.DictReader(io.StringIO(text))
    fields = reader.fieldnames or []
    if not required.issubset(fields) or len(fields)!=len(set(fields)):
        raise ValueError("Unexpected provider CSV schema: " + str(fields[:8]))
    rows = list(reader)
    if any(None in row or any(v is None for v in row.values()) for row in rows):
        raise ValueError("Malformed provider CSV row")
    return fields, rows
def ring_contains(ring, x, y):
    inside = False
    for (ax,ay), (bx,by) in zip(ring,ring[1:]+ring[:1]):
        if abs((x-ax)*(by-ay)-(y-ay)*(bx-ax)) < 1e-11 and min(ax,bx)<=x<=max(ax,bx) and min(ay,by)<=y<=max(ay,by):
            return True
        if (ay>y)!=(by>y) and x < (bx-ax)*(y-ay)/(by-ay)+ax:
            inside = not inside
    return inside
def polygons(geometry):
    if geometry["type"] == "Polygon": return [geometry["coordinates"]]
    if geometry["type"] == "MultiPolygon": return geometry["coordinates"]
    raise ValueError("Expected Polygon/MultiPolygon")
def contains(geometry, x, y):
    return any(ring_contains(p[0],x,y) and not any(ring_contains(h,x,y) for h in p[1:]) for p in polygons(geometry))
def bounds(geometry):
    coords = [p for polygon in polygons(geometry) for ring in polygon for p in ring]
    return [min(p[0] for p in coords),min(p[1] for p in coords),max(p[0] for p in coords),max(p[1] for p in coords)]
def boundary(config):
    huc = config["huc10"]
    if not re.fullmatch(r"\d{10}", huc): raise ValueError("Invalid HUC10")
    address = url(config["boundary_url"]+"/query", {"where":f"huc10='{huc}'","outFields":"huc10,name,areasqkm","returnGeometry":"true","outSR":4326,"f":"geojson"})
    data = json.loads(get(address))
    fs = data.get("features",[])
    if data.get("type")!="FeatureCollection" or len(fs)!=1 or fs[0]["properties"].get("huc10")!=huc:
        raise ValueError("WBD did not return the expected unique hydrologic unit")
    b = bounds(fs[0]["geometry"])
    if not all(math.isfinite(x) for x in b) or not (-180<=b[0]<b[2]<=180 and -90<=b[1]<b[3]<=90):
        raise ValueError("Invalid WBD geometry bounds")
    return data, address
def wqp(config, kind, **params):
    return url(config["wqp_base"]+"/"+kind+"/search", {"mimeType":"csv","providers":config["provider"],**params})
def discover(config, geometry):
    bbox = ",".join(str(v) for v in bounds(geometry))
    address = wqp(config,"Station",bBox=bbox)
    fields, rows = csv_data(get(address),STATION_FIELDS)
    if not fields: raise ValueError("Station discovery returned no CSV")
    features = {}
    priority = set(config["priority_station_ids"])
    for r in rows:
        if r["MonitoringLocationTypeName"] not in SURFACE:
            continue
        try: x,y = float(r["LongitudeMeasure"]),float(r["LatitudeMeasure"])
        except (ValueError,TypeError): continue
        if not math.isfinite(x) or not math.isfinite(y) or not contains(geometry,x,y): continue
        sid=r["MonitoringLocationIdentifier"]
        if not sid: continue
        props = dict(r)
        props["plan_priority"] = sid in priority
        feature={"type":"Feature","geometry":{"type":"Point","coordinates":[x,y]},"properties":props}
        if sid in features and features[sid]!=feature: raise ValueError("Conflicting station metadata: "+sid)
        features[sid]=feature
    if not features: raise ValueError("No surface stations inside boundary; check inputs")
    return {"type":"FeatureCollection","features":[features[k] for k in sorted(features)]},address

def result_rows(config, year, station_ids, today):
    # Limit annual requests to verified, plan-listed station IDs; preserve all source columns and replicates.
    if not station_ids: raise ValueError("No verified priority stations")
    end=min(today,dt.date(year,12,31))
    address=wqp(config,"Result",siteid=";".join(station_ids),startDateLo=f"01-01-{year}",startDateHi=end.strftime("%m-%d-%Y"))
    fields, rows=csv_data(get(address),RESULT_FIELDS)
    allowed=set(station_ids)
    for r in rows:
        day=dt.date.fromisoformat(r["ActivityStartDate"])
        if r["MonitoringLocationIdentifier"] not in allowed or day.year!=year or day>end:
            raise ValueError("Out-of-scope result returned by provider")
    # A 204 explicitly denotes no results. Leave a header-only file.
    fields=fields or sorted(RESULT_FIELDS)
    buf=io.StringIO(); writer=csv.DictWriter(buf,fieldnames=fields,lineterminator="\n")
    writer.writeheader();writer.writerows(rows)
    return buf.getvalue(),rows,address

def summarize(rows):
    # Inventory only, not regulatory compliance or QA acceptance. Keep distinct fractions and units.
    groups={}
    for row in rows:
        key=tuple(row.get(k,"") for k in ("MonitoringLocationIdentifier","CharacteristicName","ResultSampleFractionText","ResultMeasure/MeasureUnitCode"))
        g=groups.setdefault(key,{"station":key[0],"characteristic":key[1],"fraction":key[2],"unit":key[3],"records":0})
        g["records"]+=1
    return sorted(groups.values(),key=lambda g:(g["station"],g["characteristic"],g["fraction"],g["unit"]))

def json_write(path,obj): atomic_write(path,json.dumps(obj,ensure_ascii=False,indent=2)+"\n")
def run(config, root, years_per_run, today, explicit_year=None):
    root.mkdir(parents=True,exist_ok=True)
    manifest_path=root/"manifest.json"
    manifest=json.loads(manifest_path.read_text()) if manifest_path.exists() else {"years":{}}
    if manifest.get("huc10",config["huc10"])!=config["huc10"]: raise ValueError("Archive configuration changed")
    boundary_data,boundary_request=boundary(config)
    stations,station_request=discover(config,boundary_data["features"][0]["geometry"])
    ids=sorted(f["properties"]["MonitoringLocationIdentifier"] for f in stations["features"] if f["properties"]["plan_priority"])
    if not ids: raise ValueError("No verified plan-listed stations")
    # Changed station scope invalidates coverage claims until historical batches are refreshed.
    if manifest.get("priority_station_ids",ids)!=ids: raise ValueError("Priority station scope changed; version archive before reprocessing")
    if explicit_year is not None:
        if not config["start_year"]<=explicit_year<=today.year: raise ValueError("Year outside configured archive")
        selected=[explicit_year]
    else:
        selected=[today.year]
        if today.year>config["start_year"]: selected.append(today.year-1)
        selected += [y for y in range(config["start_year"],today.year-1) if str(y) not in manifest["years"]][:years_per_run]
    json_write(root/"boundary.geojson",boundary_data)
    atomic_write(root/"stations.geojson",json.dumps(stations,ensure_ascii=False,separators=(",",":"))+"\n")
    for year in selected:
        content,rows,address=result_rows(config,year,ids,today)
        rel=f"results/{year}.csv"
        atomic_write(root/rel,content)
        manifest["years"][str(year)]={"file":rel,"records":len(rows),"sha256":hashlib.sha256(content.encode()).hexdigest(),"request":address,"retrieved_utc":dt.datetime.now(dt.timezone.utc).isoformat(),"groups":summarize(rows)}
        print(f"{year}: {len(rows)} source records")
    manifest.update({"id":config["id"],"name":config["name"],"huc10":config["huc10"],"boundary_scope":config["boundary_scope"],"boundary_request":boundary_request,"station_request":station_request,"station_count":len(stations["features"]),"priority_station_ids":ids,"unmatched_priority_ids":sorted(set(config["priority_station_ids"])-set(ids)),"start_year":config["start_year"],"provider":config["provider"],"updated_utc":dt.datetime.now(dt.timezone.utc).isoformat(),"status":"Source records; not independently quality-assured or assessed for compliance"})
    json_write(manifest_path,manifest)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config",default="config/clear-creek.json")
    p.add_argument("--year",type=int)
    p.add_argument("--backfill-years",type=int,default=2)
    a=p.parse_args()
    cfg=json.loads((ROOT/a.config).read_text())
    if not re.fullmatch(r"[a-z0-9-]+",cfg["id"]):p.error("Invalid watershed id")
    if not 0<=a.backfill_years<=5:p.error("Backfill years must be 0–5")
    run(cfg,ROOT/"data"/"watersheds"/cfg["id"],a.backfill_years,dt.datetime.now(dt.timezone.utc).date(),a.year)
if __name__=="__main__": main()
