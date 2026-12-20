"""Archive USGS OGC daily values and ERA5 regional precipitation samples."""
import argparse, csv, datetime as dt, hashlib, io, json, math
from pathlib import Path
from urllib.parse import urlparse
from scripts.collect_watershed import ROOT, bounds, contains, get, url, json_write, atomic_write

USGS="https://api.waterdata.usgs.gov/ogcapi/v1/collections/"
RAIN="https://archive-api.open-meteo.com/v1/archive"
FIELDS=["location","date","parameter","statistic","series","value","unit","approval","qualifier","last_modified","result_id"]
RFIELDS=["date","cell","precipitation_mm"]
def dump(rows,fields):
    out=io.StringIO(); w=csv.DictWriter(out,fieldnames=fields,lineterminator="\n");w.writeheader();w.writerows(rows);return out.getvalue()
def pages(address):
    visited=set()
    while address:
        if urlparse(address).hostname!="api.waterdata.usgs.gov" or address in visited or len(visited)>=100:
            raise ValueError("Invalid or excessive USGS pagination")
        visited.add(address)
        doc=json.loads(get(address))
        features=doc.get("features")
        if not isinstance(features,list):raise ValueError("Invalid USGS response")
        yield from features
        address=next((link["href"] for link in doc.get("links",[]) if link.get("rel")=="next"),None)
def gauge_metadata(cfg,geometry):
    features=[]
    for station in cfg["usgs_gauges"]:
        doc=json.loads(get(USGS+"monitoring-locations/items/"+station+"?f=json"))
        if doc["properties"]["id"]!=station or doc["geometry"]["type"]!="Point" or not contains(geometry,*doc["geometry"]["coordinates"]):
            raise ValueError("Gauge not verified within regional boundary: "+station)
        features.append({"type":"Feature","geometry":doc["geometry"],"properties":doc["properties"]})
    return {"type":"FeatureCollection","features":features}
def hydro_rows(cfg,year,end):
    rows=[]; requests=[]; seen=set()
    for site in cfg["usgs_gauges"]:
        for parameter in cfg["parameters"]:
            address=url(USGS+"daily/items",{"f":"json","monitoring_location_id":site,"parameter_code":parameter,"statistic_id":cfg["statistic_id"],"datetime":f"{year}-01-01/{end}","limit":1000})
            requests.append(address)
            for feature in pages(address):
                p=feature["properties"]; day=dt.date.fromisoformat(p["time"])
                if p["monitoring_location_id"]!=site or p["parameter_code"]!=parameter or p["statistic_id"]!=cfg["statistic_id"] or day.year!=year or day>end: raise ValueError("Unexpected daily result scope")
                fid=feature["id"]
                if fid in seen: raise ValueError("Duplicate USGS result ID")
                seen.add(fid)
                rows.append(dict(location=site,date=day.isoformat(),parameter=parameter,statistic=p["statistic_id"],series=p["time_series_id"],value=p["value"],unit=p["unit_of_measure"],approval=p["approval_status"],qualifier=json.dumps(p["qualifier"],ensure_ascii=False) if p["qualifier"] is not None else "",last_modified=p["last_modified"],result_id=fid))
    return sorted(rows,key=lambda x:(x["location"],x["parameter"],x["series"],x["date"])),requests
def sample_points(geometry,spacing):
    xmin,ymin,xmax,ymax=bounds(geometry)
    points=[(round(x*spacing,6),round(y*spacing,6)) for y in range(math.ceil(ymin/spacing),math.floor(ymax/spacing)+1) for x in range(math.ceil(xmin/spacing),math.floor(xmax/spacing)+1) if contains(geometry,round(x*spacing,6),round(y*spacing,6))]
    if not points or len(points)>30:raise ValueError("Expected 1–30 sampling points")
    return points
def rain_parse(payload,points,start,end,timezone):
    if not isinstance(payload,list):payload=[payload]
    if len(payload)!=len(points):raise ValueError("Unexpected rainfall location count")
    cells={}; rows={}
    for i,d in enumerate(payload):
        if d.get("location_id",0)!=i or d["timezone"]!=timezone or d["daily_units"]["precipitation_sum"]!="mm":raise ValueError("Rainfall schema/units mismatch")
        lon,lat=round(d["longitude"],4),round(d["latitude"],4)
        cid=f"{lat:.4f},{lon:.4f}"
        cell=cells.setdefault(cid,{"id":cid,"latitude":lat,"longitude":lon,"requested_points":[]})
        cell["requested_points"].append(list(points[i]))
        dates,values=d["daily"]["time"],d["daily"]["precipitation_sum"]
        if len(dates)!=len(values) or len(set(dates))!=len(dates):raise ValueError("Rainfall array mismatch")
        for day,v in zip(dates,values):
            date=dt.date.fromisoformat(day)
            if not start<=date<=end:raise ValueError("Unexpected rainfall date")
            if v is None:continue
            if isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) or v<0:raise ValueError("Invalid rainfall")
            k=(day,cid)
            if k in rows and rows[k]!=v:raise ValueError("Conflicting values for same returned cell")
            rows[k]=v
    if not rows:raise ValueError("Provider returned no usable precipitation")
    return [dict(date=d,cell=c,precipitation_mm=v) for (d,c),v in sorted(rows.items())],list(cells.values())
def rainfall(cfg,geometry,year,end):
    points=sample_points(geometry,cfg["rain_sample_spacing_degrees"])
    start=dt.date(year,1,1)
    address=url(RAIN,{"latitude":",".join(str(y) for x,y in points),"longitude":",".join(str(x) for x,y in points),"start_date":str(start),"end_date":str(end),"daily":"precipitation_sum","timezone":cfg["rain_timezone"],"models":cfg["rain_model"],"cell_selection":"nearest"})
    rows,cells=rain_parse(json.loads(get(address)),points,start,end,cfg["rain_timezone"])
    return rows,cells,address
def run(cfg,root,geometry,today,year=None,backfill=1):
    root.mkdir(parents=True,exist_ok=True)
    path=root/"manifest.json"
    manifest=json.loads(path.read_text()) if path.exists() else {"years":{}}
    if manifest.get("configuration",cfg)!=cfg:raise ValueError("Version this archive before changing its configuration")
    gauges=gauge_metadata(cfg,geometry)
    cutoff=today-dt.timedelta(days=7)
    years=[year] if year is not None else list(dict.fromkeys([cutoff.year,cutoff.year-1]+[y for y in range(cfg["start_year"],cutoff.year-1) if str(y) not in manifest["years"]][:backfill]))
    for y in years:
        if not cfg["start_year"]<=y<=cutoff.year:raise ValueError("Year outside archive")
        end=min(dt.date(y,12,31),cutoff)
        hydro,hrequests=hydro_rows(cfg,y,end)
        rain,cells,rrequest=rainfall(cfg,geometry,y,end)
        if manifest.get("rain_cells",cells)!=cells:raise ValueError("Returned rain grid changed; version archive before mixing cells")
        items={}
        for name,records,fields,requests in [("hydrology",hydro,FIELDS,hrequests),("rainfall",rain,RFIELDS,[rrequest])]:
            rel=f"{name}/{y}.csv"; data=dump(records,fields)
            atomic_write(root/rel,data)
            items[name]={"file":rel,"records":len(records),"sha256":hashlib.sha256(data.encode()).hexdigest(),"requests":requests}
        manifest["years"][str(y)]={**items,"through":str(end),"retrieved_utc":dt.datetime.now(dt.timezone.utc).isoformat()}
        manifest.update({"configuration":cfg,"rain_cells":cells,"scope":"Distinct returned ERA5 grid samples; not watershed-area weighted or gauges. USGS daily mean observations retain provider series, units, approval and qualifier.","updated_utc":dt.datetime.now(dt.timezone.utc).isoformat()})
        json_write(root/"gauges.geojson",gauges);json_write(path,manifest)
        print(y,len(hydro),"hydrology records;",len(rain),"rainfall cell-days;",len(cells),"distinct cells")
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--config",default="config/environment-clear-creek.json");p.add_argument("--year",type=int);p.add_argument("--backfill-years",type=int,default=1)
    a=p.parse_args(); cfg=json.loads((ROOT/a.config).read_text())
    if not 0<=a.backfill_years<=3:p.error("Backfill years must be 0–3")
    geometry=json.loads((ROOT/"data/watersheds"/cfg["id"]/"boundary.geojson").read_text())["features"][0]["geometry"]
    run(cfg,ROOT/"data/environment"/cfg["id"],geometry,dt.datetime.now(dt.timezone.utc).date(),a.year,a.backfill_years)
if __name__=="__main__":main()
