"""Bounded USGS Annual NLCD WCS collection in a separate release-unpinned archive."""
import argparse, datetime as dt, hashlib, json, math, os, tempfile
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np
from rasterio.io import MemoryFile
from shapely.geometry import shape
from shapely.ops import transform
from pyproj import Transformer
from scripts.collect_watershed import ROOT, url, json_write
from scripts.collect_satellite import digest
from scripts.landscape_research import config, setup, read_native

WCS="https://dmsdata.cr.usgs.gov/geoserver/mrlc_Land-Cover-Native_conus_year_data/wcs"
VERSION="USGS WCS service release not independently pinned; not Collection 1.0"
PRIORITY=[2017,2018,2023,2016,1990,2013,2020,2021,2022,1985]

def plan_years(existing,count,year=None):
    if not 0<=count<=4: raise ValueError("Backfill must be 0–4")
    if year is not None:
        if not 1985<=year<=2023: raise ValueError("Year outside supported study interval")
        return [] if str(year) in existing else [year]
    return [y for y in dict.fromkeys(PRIORITY+list(range(1985,2024))) if str(y) not in existing][:count]

def verify_values(v,mask,g,classes,n):
    if (v.dtype!=np.uint8 or list(v.shape)!=g["shape"] or np.any(v[~mask]!=0)
        or np.any(~np.isin(v,[0]+list(map(int,classes)))) or int((v>0).sum())!=n or n<=0):
        raise ValueError("Invalid WCS categorical samples")
    return v

def read_snapshot(path,entry,mask,g,classes):
    if entry["grid"]!=g or entry["version"]!=VERSION: raise ValueError("Service grid or provenance mismatch")
    p=path/entry["archive"]
    if digest(p)!=entry["archive_sha256"]: raise ValueError("WCS archive checksum mismatch")
    with np.load(p,allow_pickle=False) as d:
        return verify_values(d["land_cover"],mask,g,classes,entry["valid_centers"])

def retrieve(address):
    with urlopen(Request(address,headers={"User-Agent":"DeepCanopyWatershed/0.2"}),timeout=90) as response:
        b=response.read(30_000_001)
    if len(b)>30_000_000: raise ValueError("WCS payload exceeds 30 MB")
    return b

def collect(root=ROOT,year=None,count=3):
    cfg=config(root); sat,_,a,mask,g,_=setup(root,cfg)
    path=root/"data/land-cover-service"/cfg["watershed"]; path.mkdir(parents=True,exist_ok=True)
    mp=path/"manifest.json"
    m=json.loads(mp.read_text()) if mp.exists() else {"grid":g,"version":VERSION,"years":{}}
    if m["grid"]!=g or m["version"]!=VERSION: raise ValueError("Service archive grid/version mismatch")
    classes=cfg["land_cover"]["classes"]
    geometry=shape(json.loads((root/"data/watersheds"/cfg["watershed"]/"boundary.geojson").read_text())["features"][0]["geometry"])
    bounds=transform(Transformer.from_crs(4326,5070,always_xy=True).transform,geometry).bounds
    bbox=[math.floor(bounds[0]/30)*30-30,math.floor(bounds[1]/30)*30-30,math.ceil(bounds[2]/30)*30+30,math.ceil(bounds[3]/30)*30+30]
    for y in plan_years(m["years"],count,year):
        address=url(WCS,{"service":"WCS","version":"1.0.0","coverage":"mrlc_Land-Cover-Native_conus_year_data:Land-Cover-Native_conus_year_data","BBOX":",".join(map(str,bbox)),"CRS":"EPSG:5070","time":f"{y}-01-01T00:00:00.000Z","format":"image/geotiff","resx":30,"resy":30,"request":"GetCoverage"})
        b=retrieve(address)
        with MemoryFile(b) as mem,mem.open() as src:
            if src.crs.to_epsg()!=5070: raise ValueError("Unexpected WCS CRS")
            v=read_native(src,sat,a,mask,classes)
            native_grid={"crs":str(src.crs),"transform":list(src.transform)[:6],"shape":[src.height,src.width]}
        n=int((v>0).sum());verify_values(v,mask,g,classes,n)
        fname=f"{y}.npz"
        with tempfile.NamedTemporaryFile(dir=path,suffix=".npz",delete=False) as f:
            np.savez_compressed(f,land_cover=v)
            tmp=f.name
        os.replace(tmp,path/fname)
        m["years"][str(y)]={"year":y,"product":f"USGS Annual NLCD WCS land-cover {y}","version":VERSION,"source":address,"source_sha256":hashlib.sha256(b).hexdigest(),"archive":fname,"archive_sha256":digest(path/fname),"native_grid":native_grid,"valid_centers":n,"grid":g,"retrieved_utc":dt.datetime.now(dt.timezone.utc).isoformat()}
        json_write(mp,m)
        print("Service snapshot",y,n,"valid centers",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--year",type=int);p.add_argument("--backfill",type=int,default=3)
    a=p.parse_args();collect(year=a.year,count=a.backfill)
if __name__=="__main__":main()
