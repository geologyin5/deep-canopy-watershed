"""Harvey pilot independent evidence (not causal attribution or an inundation truth map)."""
import argparse, csv, datetime as dt, hashlib, html, io, json, math
from collections import defaultdict
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.io import MemoryFile
from shapely.geometry import shape, mapping
from shapely.ops import transform, unary_union
from shapely import make_valid
from pyproj import Transformer
from scripts.collect_watershed import ROOT, get, url, json_write
from scripts.collect_satellite import digest, sample_native
from scripts.landscape_research import config, setup, read_native, event_compare, load_cover, archive_manifest, groups
from scripts.reference_study import read_samples

OUT = ROOT / "data/harvey/clear-creek"
SAT = ROOT / "data/satellite/clear-creek"
ENV = ROOT / "data/environment/clear-creek"
WCS = "https://dmsdata.cr.usgs.gov/geoserver/mrlc_Land-Cover-Native_conus_year_data/wcs"
FLOOD = "https://arcgis.cuahsi.org/arcgis/rest/services/MaximumFloodExtents_Harvey2017/MapServer/0"
FEMA = "https://services.arcgis.com/VZFBz62gxB8VrbIS/ArcGIS/rest/services/HurricaneHarvey_Floodplain/FeatureServer/16"

def bounded_binary(address, limit=30_000_000):
    with urlopen(Request(address, headers={"User-Agent":"DeepCanopyWatershed/0.2"}), timeout=90) as resp:
        b = resp.read(limit+1)
    if len(b)>limit: raise ValueError("Source exceeded byte budget")
    return b

def geometry():
    return shape(json.loads((ROOT/"data/watersheds/clear-creek/boundary.geojson").read_text())["features"][0]["geometry"])

def land():
    cfg=config(); sat, _, a, mask, g, sig=setup(ROOT,cfg)
    archive=ROOT/"data/land-cover/clear-creek"
    m=archive_manifest(archive,cfg,g,sig)
    v=load_cover(archive,m,2016)
    if v is not None:
        meta={"source":m["years"]["2016"],"product":m["product"],"version":"pinned archive"}
    else:
        # Separate service-derived diagnostic: never append an unverified release to the pinned annual archive.
        xmin,ymin,xmax,ymax=transform(Transformer.from_crs(4326,5070,always_xy=True).transform,geometry()).bounds
        bbox=[math.floor(xmin/30)*30-30,math.floor(ymin/30)*30-30,math.ceil(xmax/30)*30+30,math.ceil(ymax/30)*30+30]
        address=url(WCS,{"service":"WCS","version":"1.0.0","coverage":"mrlc_Land-Cover-Native_conus_year_data:Land-Cover-Native_conus_year_data","BBOX":",".join(map(str,bbox)),"CRS":"EPSG:5070","time":"2016-01-01T00:00:00.000Z","format":"image/geotiff","resx":30,"resy":30,"request":"GetCoverage"})
        b=bounded_binary(address)
        with MemoryFile(b) as mem, mem.open() as src:
            if src.crs.to_epsg()!=5070: raise ValueError("Unexpected WCS CRS")
            v=read_native(src,sat,a,mask,cfg["land_cover"]["classes"])
            meta={"source":address,"product":"USGS Annual NLCD WCS land-cover 2016","version":"service release not independently pinned; separate from Collection 1.0 archive","source_sha256":hashlib.sha256(b).hexdigest(),"transform":list(src.transform)[:6],"shape":[src.height,src.width]}
    np.savez_compressed(OUT/"land2016.npz",land_cover=v)
    json_write(OUT/"land2016.json",{**meta,"year":2016,"grid":g,"valid_centers":int((v>0).sum()),"archive_sha256":digest(OUT/"land2016.npz")})
    print("2016 land-cover valid centers:",int((v>0).sum()))

def arcgis_extent(layer, geom):
    # Object-ID enumeration detects incomplete or silently truncated responses.
    query=layer+"/query"
    params={"where":"1=1","geometry":",".join(map(str,geom.bounds)),"geometryType":"esriGeometryEnvelope","inSR":4326,"spatialRel":"esriSpatialRelIntersects"}
    address=url(query,{**params,"returnIdsOnly":"true","f":"json"})
    raw=get(address); response=json.loads(raw)
    ids=response.get("objectIds")
    if not isinstance(ids,list) or not ids or len(ids)>5000: raise ValueError("No usable flood feature IDs or excessive source scope")
    if len(set(ids))!=len(ids): raise ValueError("Duplicate IDs")
    records=[]; sources=[{"url":address,"sha256":hashlib.sha256(raw.encode()).hexdigest()}]
    for i in range(0,len(ids),20):
        part=sorted(ids)[i:i+20]
        address=url(query,{"objectIds":",".join(map(str,part)),"outFields":"*","returnGeometry":"true","outSR":4326,"geometryPrecision":6,"f":"geojson"})
        raw=get(address); d=json.loads(raw)
        features=d.get("features",[])
        if d.get("type")!="FeatureCollection" or len(features)!=len(part) or d.get("exceededTransferLimit"): raise ValueError("Incomplete flood feature batch")
        sources.append({"url":address,"sha256":hashlib.sha256(raw.encode()).hexdigest()})
        for f in features:
            geo=shape(f["geometry"])
            if geo.geom_type not in ("Polygon","MultiPolygon"): raise ValueError("Non-polygon flood source")
            clipped=make_valid(geo).intersection(geom)
            if not clipped.is_empty and clipped.area>0: records.append(clipped)
    if not records: raise ValueError("No flood polygons intersect watershed")
    return unary_union(records),sources

def flood():
    cfg=config(); sat, _, a, mask, g,_=setup(ROOT,cfg); geom=geometry()
    attempts=[]
    for layer,name in [(FLOOD,"USACE HEC-RAS modeled maximum inundation, CUAHSI archive"),(FEMA,"FEMA Harvey riverine depth/flood polygon layer, ArcGIS archive")]:
        try:
            poly,sources=arcgis_extent(layer,geom)
            forward=Transformer.from_crs(4326,sat["epsg"],always_xy=True).transform
            mapped=rasterize([(transform(forward,poly),1)],out_shape=mask.shape,transform=a).astype(bool)&mask
            if not mapped.any(): raise ValueError("No native sample centers intersect extent")
            # No documented modeled domain mask: absence of polygon is unknown, not dry.
            values=np.where(mapped,1,0).astype("uint8")
            np.savez_compressed(OUT/"flood2017.npz",mapped=values)
            json_write(OUT/"flood2017.geojson",{"type":"FeatureCollection","features":[{"type":"Feature","geometry":mapping(poly),"properties":{"classification":"mapped inundation extent","source":name}}]})
            json_write(OUT/"flood2017.json",{"product":name,"layer":layer,"sources":sources,"grid":g,"mapped_centers":int(mapped.sum()),"outside_or_unknown_centers":int((mask&~mapped).sum()),"outside_semantics":"outside mapped polygon; not verified non-inundated, no modeled coverage mask","archive_sha256":digest(OUT/"flood2017.npz"),"map_sha256":digest(OUT/"flood2017.geojson"),"prior_attempts":attempts})
            print("Flood mapped sample centers:",int(mapped.sum()))
            return
        except Exception as e:
            attempts.append({"layer":layer,"error":str(e)})
            print("Flood source unavailable:",layer,str(e),flush=True)
    raise RuntimeError("No verified flood extent collected: "+str(attempts))

def verified_csv(meta):
    p=ENV/meta["file"]
    if digest(p)!=meta["sha256"]: raise ValueError("Environment checksum mismatch")
    with p.open(newline="") as f: return list(csv.DictReader(f))

def environment_summary():
    m=json.loads((ENV/"manifest.json").read_text())
    cells={x["id"] for x in m["rain_cells"]}
    years=[]
    for year in (2016,2017,2018):
        entry=m["years"].get(str(year))
        if not entry:
            years.append({"year":year,"status":"missing"}); continue
        rain=verified_csv(entry["rainfall"]); hydro=verified_csv(entry["hydrology"])
        dates=[(dt.date(year,8,25)+dt.timedelta(days=i)).isoformat() for i in range(8)]
        byday=defaultdict(dict)
        for r in rain:
            if r["date"] in dates: byday[r["date"]][r["cell"]]=float(r["precipitation_mm"])
        daily=[{"date":d,"mean_mm":sum(byday[d].values())/len(cells) if cells and set(byday[d])==cells else None} for d in dates]
        total=sum(x["mean_mm"] for x in daily) if all(x["mean_mm"] is not None for x in daily) else None
        series=defaultdict(list)
        for r in hydro:
            if r["date"] not in dates or not r["value"]: continue
            v=float(r["value"])
            if math.isfinite(v): series[(r["location"],r["parameter"],r["series"],r["unit"],r["approval"])].append({"date":r["date"],"value":v,"qualifier":r["qualifier"]})
        years.append({"year":year,"status":"archived","annual_rain_cell_days":len(rain),"annual_gauge_records":len(hydro),"event_rain_mm":total,"rain_daily":daily,"gauge_series":[{"station":k[0],"parameter":k[1],"series":k[2],"unit":k[3],"approval":k[4],"days":v,"maximum_daily_mean":max(x["value"] for x in v)} for k,v in sorted(series.items())],"rain_sha256":entry["rainfall"]["sha256"],"gauge_sha256":entry["hydrology"]["sha256"]})
    return years

def report():
    cfg=config(); _,_,a,mask,g,_=setup(ROOT,cfg)
    sm=json.loads((SAT/"manifest.json").read_text())
    periods=["2016-Q3","2017-Q3","2018-Q3"]
    ds=[read_samples(SAT,sm["periods"][p],("all","ndvi","nbr","water"),g["shape"]) for p in periods]
    ok=event_compare(ds)
    out={"periods":periods,"comparisons":[],"scope":"Same-quarter paired dry spectral sample centers. External modeled flood polygons are not field truth. Outside polygon is unknown, not verified dry. Exclusion of water-marked spectral samples may bias flood-stratified comparison.","environment":environment_summary(),"satellite_sha256":{p:sm["periods"][p]["sha256"] for p in periods}}
    zones={"all paired":ok}
    landmeta=OUT/"land2016.json"; floodmeta=OUT/"flood2017.json"
    if landmeta.exists():
        meta=json.loads(landmeta.read_text())
        if meta["grid"]!=g or digest(OUT/"land2016.npz")!=meta["archive_sha256"]: raise ValueError("Land archive mismatch")
        with np.load(OUT/"land2016.npz") as d: lc=d["land_cover"]
        out["land"]=meta
        zones.update({k:ok&v for k,v in groups(lc,cfg["land_cover"]).items()})
    if floodmeta.exists():
        meta=json.loads(floodmeta.read_text())
        if meta["grid"]!=g or digest(OUT/"flood2017.npz")!=meta["archive_sha256"]: raise ValueError("Flood archive mismatch")
        with np.load(OUT/"flood2017.npz") as d: floodmask=d["mapped"]==1
        out["flood"]=meta
        for name,m in list(zones.items()):
            zones[name+" / mapped extent"]=m&floodmask
            zones[name+" / outside or unknown"]=m&~floodmask
    for name,m in zones.items():
        for key,vs in {"NDVI":[d["ndvi"] for d in ds],"NBR":[d["nbr"] for d in ds],"spectral score":[sm["config"]["weights"][0]*d["ndvi"]+sm["config"]["weights"][1]*d["nbr"] for d in ds]}.items():
            n=int(m.sum())
            out["comparisons"].append({"group":name,"metric":key,"n":n,"means":[float(v[m].mean()) if n else None for v in vs]})
    json_write(OUT/"report.json",out)
    def render(v):
        return "—" if v is None else html.escape(f"{v:.5f}" if isinstance(v,float) else str(v))
    rows="".join("<tr>"+"".join("<td>"+render(v)+"</td>" for v in [r["group"],r["metric"],r["n"],*r["means"]])+"</tr>" for r in out["comparisons"])
    erows="".join("<tr>"+"".join("<td>"+render(v)+"</td>" for v in [r["year"],r["status"],r.get("event_rain_mm"),r.get("annual_gauge_records")])+"</tr>" for r in out["environment"])
    grows="".join("<tr>"+"".join("<td>"+render(v)+"</td>" for v in [r["year"],x["station"],x["parameter"],x["series"],x["approval"],x["unit"],len(x["days"]),x["maximum_daily_mean"]])+"</tr>" for r in out["environment"] for x in r.get("gauge_series",[]))
    landstatus=html.escape(out.get("land",{}).get("product","Not collected"))
    floodstatus=html.escape(out.get("flood",{}).get("product","Not collected"))
    links='<a href="report.json">Download report and provenance (JSON)</a>'
    if "flood" in out: links+=' · <a href="flood2017.geojson">Download mapped inundation (GeoJSON)</a>'
    page=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Harvey evidence | DeepCanopy</title><link rel="stylesheet" href="../../../assets/site.css"><main class="interior"><a href="../../../landscape.html">← Landscape research</a><h1>Hurricane Harvey: independent evidence</h1><p>{html.escape(out["scope"])}</p><section class="panel"><h2>Historical rainfall and gauge context</h2><p>August 25–September 1 in each year. ERA5 complete-cell mean, not a gauge observation or area-weighted basin precipitation. USGS daily means, not instantaneous peaks.</p><div class="table-scroll"><table><thead><tr><th>Year</th><th>Archive status</th><th>8-day rainfall (mm)</th><th>Annual gauge records</th></tr></thead><tbody>{erows}</tbody></table></div><div class="table-scroll"><table><thead><tr><th>Year</th><th>Gauge</th><th>Parameter</th><th>Series</th><th>Approval</th><th>Source unit</th><th>Records</th><th>Maximum daily mean</th></tr></thead><tbody>{grows}</tbody></table></div></section><section class="panel"><h2>Matched landscape comparisons</h2><p>Land cover: {landstatus}. Flood extent: {floodstatus}.</p><p>NDVI, NBR and weighted spectral score are descriptive. Flood extent is modeled; outside the polygons is not independently verified non-inundated. No CDR calibration or causal inference.</p><div class="table-scroll"><table><thead><tr><th>Group</th><th>Metric</th><th>Matched centers</th><th>2016 Q3</th><th>2017 Q3</th><th>2018 Q3</th></tr></thead><tbody>{rows}</tbody></table></div><p>{links}</p></section></main></html>"""
    (OUT/"index.html").write_text(page,encoding="utf-8")
    print("Harvey report generated:",len(out["comparisons"]),"comparison rows")

def main():
    p=argparse.ArgumentParser(); p.add_argument("mode",choices=("land","flood","report")); a=p.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    {"land":land,"flood":flood,"report":report}[a.mode]()
if __name__=="__main__": main()
