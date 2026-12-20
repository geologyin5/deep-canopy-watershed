"""Quarterly Landsat C2 L2 systematic sample archive, not a land-cover classifier."""
import argparse
import calendar
import datetime as dt
import hashlib
import io
import json
import os
import tempfile
from pathlib import Path
from urllib.parse import urlparse
import numpy as np
import rasterio
import fsspec
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.windows import Window
from shapely.geometry import shape, mapping, box
from shapely.ops import transform, unary_union
from pyproj import Transformer
from scripts.collect_watershed import ROOT, get, url, json_write

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def period_bounds(year, quarter):
    month = 3 * quarter - 2
    return f"{year}-{month:02d}-01T00:00:00Z", f"{year}-{month+2:02d}-{calendar.monthrange(year,month+2)[1]}T23:59:59Z"

def catalog(cfg, bbox, year, quarter):
    start,end = period_bounds(year,quarter)
    address = url(cfg["stac"], {"collections":"landsat-c2-l2","bbox":",".join(map(str,bbox)), "datetime":start+"/"+end,"limit":100})
    initial = address
    items = {}
    for _ in range(30):
        page = json.loads(get(address))
        for item in page["features"]:
            a,p = item["assets"],item["properties"]
            if "_T1" in item["id"] and all(k in a for k in ("red","nir08","swir22","qa_pixel","qa_radsat")):
                items[item["id"]] = item
        nxt = next((l for l in page.get("links",[]) if l["rel"]=="next"),None)
        if not nxt:
            break
        if nxt.get("method","GET") != "GET" or urlparse(nxt["href"]).netloc != urlparse(initial).netloc:
            raise ValueError("Unexpected STAC paging")
        address = nxt["href"]
    else: raise ValueError("STAC pagination limit exceeded")
    return list(items.values()),initial

def choose(items, geom, count):
    # Favor spatial coverage and low scene-level cloud, then deterministically break ties.
    def merit(i):
        coverage = shape(i["geometry"]).intersection(geom).area / geom.area
        cloud = i["properties"].get("eo:cloud_cover")
        return (-(coverage * (1-max(0,min(100,float(cloud if cloud is not None else 100)))/100)),i["id"])
    return sorted(items,key=merit)[:count]

def grid(cfg, geom):
    forward=Transformer.from_crs(4326,cfg["epsg"],always_xy=True).transform
    reverse=Transformer.from_crs(cfg["epsg"],4326,always_xy=True).transform
    g=transform(forward,geom)
    s=cfg["spacing_m"]
    x,y,X,Y=g.bounds
    x,y,X,Y=np.floor(x/s)*s,np.floor(y/s)*s,np.ceil(X/s)*s,np.ceil(Y/s)*s
    w,h=int((X-x)/s),int((Y-y)/s)
    if w*h>2_000_000: raise ValueError("Grid too large")
    a=from_origin(x,Y,s,s)
    mask=rasterize([(g,1)],out_shape=(h,w),transform=a).astype(bool)
    return g,forward,reverse,a,mask

def network(cfg, geom):
    params={"where":"ftype=460","geometry":",".join(map(str,geom.bounds)),"geometryType":"esriGeometryEnvelope","inSR":4326,"spatialRel":"esriSpatialRelIntersects"}
    ids=json.loads(get(url(cfg["flowlines"],{**params,"returnIdsOnly":"true","f":"json"})))
    if "objectIds" not in ids: raise ValueError("NHD query failed")
    features=[]
    for j in range(0,len(ids["objectIds"]),100):
        part=sorted(ids["objectIds"])[j:j+100]
        response=json.loads(get(url(cfg["flowlines"],{"objectIds":",".join(map(str,part)),"outFields":"OBJECTID,gnis_name,ftype,nhdplusid","outSR":4326,"returnGeometry":"true","f":"geojson"})))
        if len(response.get("features",[]))!=len(part): raise ValueError("Incomplete flowline response")
        for f in response["features"]:
            if f.get("geometry"):
                # Retain uncut lines so near-boundary buffers are not truncated.
                features.append(f)
    return {"type":"FeatureCollection","features":features,"source":cfg["flowlines"],"retrieved":dt.date.today().isoformat()}

def indices(red,nir,swir,qa,sat):
    valid=((qa & 63)==0)&(sat==0)&(red>0)&(nir>0)&(swir>0)
    r,n,s=[v.astype("float32") * 0.0000275 - 0.2 for v in (red,nir,swir)]
    # Negative surface reflectance and unstable ratios are excluded, not clipped.
    good=valid&(r>=0)&(n>=0)&(s>=0)&(n+r>1e-6)&(n+s>1e-6)
    ndvi=np.full(red.shape,np.nan,dtype="float32"); nbr=ndvi.copy()
    np.divide(n-r,n+r,out=ndvi,where=good)
    np.divide(n-s,n+s,out=nbr,where=good)
    water=np.where(((qa & 63)==0)&(sat==0)&(red>0),(qa&128)!=0,np.nan).astype("float32")
    return ndvi,nbr,water

def sample_native(src,cfg,a,mask):
    """Select the native pixel containing each target grid center, without overviews."""
    row,col=np.nonzero(mask)
    x,y=a*(col+0.5,row+0.5)
    tx,ty=Transformer.from_crs(cfg["epsg"],src.crs,always_xy=True).transform(x,y)
    c,r=(~src.transform)*(np.asarray(tx),np.asarray(ty))
    c,r=np.floor(c).astype(int),np.floor(r).astype(int)
    inside=(r>=0)&(r<src.height)&(c>=0)&(c<src.width)
    result=np.zeros(mask.shape,dtype=src.dtypes[0])
    if not inside.any(): return result
    r,c=r[inside],c[inside]
    r0,c0=int(r.min()),int(c.min())
    data=src.read(1,window=Window(c0,r0,int(c.max())-c0+1,int(r.max())-r0+1),masked=False)
    result[row[inside],col[inside]]=data[r-r0,c-c0]
    return result

def read_scene(item,cfg,a,mask):
    tokens={}
    out=[]
    fs=fsspec.filesystem("https",client_kwargs={"trust_env":True},block_size=1024*1024)
    for key in ("red","nir08","swir22","qa_pixel","qa_radsat"):
        href=item["assets"][key]["href"]
        p=urlparse(href)
        if p.scheme!="https" or not p.hostname.endswith(".blob.core.windows.net"): raise ValueError("Unexpected Landsat asset host")
        account=p.hostname.split(".")[0]; container=p.path.split("/")[1]
        token_key=account+"/"+container
        if token_key not in tokens:
            tokens[token_key]=json.loads(get("https://planetarycomputer.microsoft.com/api/sas/v1/token/"+token_key))["token"]
        try:
            env={"GDAL_DISABLE_READDIR_ON_OPEN":"EMPTY_DIR","GDAL_HTTP_TIMEOUT":"90","GDAL_HTTP_MAX_RETRY":"2"}
            if os.environ.get("SSL_CERT_FILE"): env["GDAL_HTTP_CAINFO"]=os.environ["SSL_CERT_FILE"]
            with rasterio.Env(**env):
                with rasterio.open(href+"?"+tokens[token_key],opener=fs.open) as src:
                    out.append(sample_native(src,cfg,a,mask))
        except Exception:
            raise RuntimeError(f"Unable to read {key} for {item['id']} (signed URL withheld)") from None
    values=indices(*out)
    return [np.where(mask,v,np.nan) for v in values]

def med(stack):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        return np.nanmedian(stack,axis=0).astype("float32")

def avg(arr,mask):
    vals=arr[mask & np.isfinite(arr)]
    return {"n":int(vals.size),"mean":round(float(vals.mean()),5) if vals.size else None}

def resistance(ndvi,nbr,baseline_ndvi,baseline_nbr,weights,minimum,threshold):
    # Use matched valid paired observations, same calendar quarter.
    v=np.isfinite(baseline_ndvi)&np.isfinite(baseline_nbr)
    n=v.sum(axis=0)
    c=weights[0]*baseline_ndvi+weights[1]*baseline_nbr
    b=np.divide(np.where(v,c,0).sum(axis=0),n,out=np.full(n.shape,np.nan),where=n>0)
    bn=np.divide(np.where(v,baseline_ndvi,0).sum(axis=0),n,out=np.full(n.shape,np.nan),where=n>0)
    t=weights[0]*ndvi+weights[1]*nbr
    eligible=(n>=minimum)&(bn>=threshold)&(b>0)&np.isfinite(t)
    r=np.full(n.shape,np.nan)
    r[eligible]=np.clip(t[eligible]/b[eligible],0,1)
    return r

def render_grid(path,values,a,reverse,mask):
    # Aggregate nonoverlapping 10×10 sample blocks; centroid for map display.
    features=[]
    for y in range(0,mask.shape[0],10):
        for x in range(0,mask.shape[1],10):
            sl=np.s_[y:y+10,x:x+10]; m=mask[sl]
            if not m.any(): continue
            xx,yy=a*(x+min(10,mask.shape[1]-x)/2,y+min(10,mask.shape[0]-y)/2)
            props={k:avg(v[sl],m) for k,v in values.items()}
            props["samples"]=int(m.sum())
            features.append({"type":"Feature","geometry":{"type":"Point","coordinates":reverse(xx,yy)},"properties":props})
    json_write(path,{"type":"FeatureCollection","features":features})

def plan_periods(cfg,today,existing,backfill,explicit=None,field_years=(),event_periods=()):
    """Bounded scheduling only; no change to sample or reference methodology."""
    if not 0<=backfill<=4: raise ValueError("backfill must be 0–4")
    current=(today.year,(today.month-1)//3+1)
    latest=(current[0]-1,4) if current[1]==1 else (current[0],current[1]-1)
    supported=[f"{y}-Q{q}" for y in range(cfg["first_year"],latest[0]+1)
               for q in range(1,5) if (y,q)<=latest]
    if explicit:
        if any(p not in supported for p in explicit):
            raise ValueError("Not a completed supported quarter")
        return list(dict.fromkeys(p for p in explicit if p not in existing))
    if not supported:return []
    latest_period=supported[-1]
    years={int(y) for y in field_years}
    def priority(p):
        y=int(p[:4])
        if cfg["baseline_start"]<=y<=cfg["baseline_end"]: return (0,p)
        # After the reference, prefer years with existing independent field archives.
        if p in event_periods: return (1,p)
        if y>cfg["baseline_end"] and y in years: return (2,p)
        return (3,p)
    historical=sorted((p for p in supported if p not in existing and p!=latest_period),key=priority)
    return ([latest_period] if latest_period not in existing else [])+historical[:backfill]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--period",action="append",help="YYYY-QN")
    parser.add_argument("--backfill",type=int,default=1)
    parser.add_argument("--config",default=str(ROOT/"config/satellite.json"))
    args=parser.parse_args()
    cfg=json.loads(Path(args.config).read_text())
    if not 0<=args.backfill<=4: parser.error("backfill 0–4")
    root=ROOT/"data/satellite"/cfg["watershed"]; root.mkdir(parents=True,exist_ok=True)
    boundary=ROOT/"data/watersheds"/cfg["watershed"]/"boundary.geojson"
    geom=shape(json.loads(boundary.read_text())["features"][0]["geometry"])
    g,forward,reverse,a,mask=grid(cfg,geom)
    flow=root/"flowlines.geojson"
    if not flow.exists(): json_write(flow,network(cfg,geom))
    lines=unary_union([transform(forward,shape(f["geometry"])) for f in json.loads(flow.read_text())["features"]])
    zones={"all":mask}
    for distance in cfg["riparian_buffers_m"]:
        zones[f"within_{distance}m"]=mask & rasterize([(lines.buffer(distance),1)],out_shape=mask.shape,transform=a).astype(bool)
    signature=hashlib.sha256(json.dumps({"config":cfg,"boundary":digest(boundary),"network":digest(flow)},sort_keys=True).encode()).hexdigest()
    mf=root/"manifest.json"
    manifest=json.loads(mf.read_text()) if mf.exists() else {"signature":signature,"periods":{}}
    if manifest["signature"]!=signature: raise ValueError("Archive configuration changed; use a new archive namespace")
    manifest.update({"config":cfg,"boundary_sha256":digest(boundary),"flowlines_sha256":digest(flow),"grid":{"transform":list(a)[:6],"shape":list(mask.shape),"n":int(mask.sum()),"epsg":cfg["epsg"]}})
    today=dt.date.today()
    parse=lambda s:(int(s[:4]),int(s[-1]))
    wm_path=boundary.parent/"manifest.json"
    field_years=json.loads(wm_path.read_text()).get("years",{}).keys() if wm_path.exists() else ()
    research=ROOT/"config/landscape-research.json"
    event_periods=set()
    if research.exists():
        study=json.loads(research.read_text())
        if study["watershed"]==cfg["watershed"]:
            for event in study["events"]:
                y,q=event["quarter"].split("-")
                event_periods.update(f"{int(y)+offset}-{q}" for offset in (-1,0,1))
    todo=plan_periods(cfg,today,manifest["periods"],args.backfill,args.period,field_years,event_periods)
    # Do not rebuild the entire archive every six hours when nothing is missing.
    maps_complete=all(e.get("status")!="sampled" or
                      (e.get("cdr") is not None and e.get("map") and (root/e["map"]).is_file())
                      for e in manifest["periods"].values())
    if not todo and mf.exists() and maps_complete:
        print("Archive up to date: no missing scheduled quarters",flush=True)
        return
    print("Collection plan:",", ".join(todo) or "repair derived maps",flush=True)
    for period in todo:
        y,q=parse(period)
        items,query=catalog(cfg,geom.bounds,y,q)
        selected=choose(items,geom,cfg["max_scenes"])
        entry={"catalog_url":query,"eligible_scenes":len(items),"scenes":[{"id":i["id"],"datetime":i["properties"]["datetime"],"cloud_cover":i["properties"].get("eo:cloud_cover"),"assets":{k:i["assets"][k]["href"] for k in ("red","nir08","swir22","qa_pixel","qa_radsat")}} for i in selected],"collected":today.isoformat()}
        if selected:
            arrays=[read_scene(i,cfg,a,mask) for i in selected]
            ndvi,nbr=med([x[0] for x in arrays]),med([x[1] for x in arrays])
            water_stack=np.array([x[2] for x in arrays])
            n=np.isfinite(water_stack).sum(axis=0)
            water=np.divide(np.nansum(water_stack,axis=0),n,out=np.full(mask.shape,np.nan),where=n>0)
            count=np.isfinite([x[0] for x in arrays]).sum(axis=0)
            archive=root/(period+".npz")
            buf=io.BytesIO(); np.savez_compressed(buf,ndvi=ndvi,nbr=nbr,water=water,valid_count=count,water_count=n,**zones)
            with tempfile.NamedTemporaryFile(dir=root,delete=False) as f: f.write(buf.getvalue()); tmp=f.name
            os.replace(tmp,archive)
            entry.update({"status":"sampled" if np.isfinite(ndvi).any() else "no_valid_samples","archive":archive.name,"sha256":digest(archive),"summary":{z:{k:avg(v,m) for k,v in {"ndvi":ndvi,"nbr":nbr,"water":water}.items()} for z,m in zones.items()}})
        else: entry["status"]="no_eligible_scenes"
        manifest["periods"][period]=entry
        json_write(mf,manifest)
        print(period,entry["status"],flush=True)
    for p,entry in manifest["periods"].items():
        if entry["status"]!="sampled": continue
        with np.load(root/entry["archive"]) as data:
            values={k:data[k] for k in ("ndvi","nbr","water")}
        baselines=[e for b,e in manifest["periods"].items() if b[-1]==p[-1] and cfg["baseline_start"]<=parse(b)[0]<=cfg["baseline_end"] and b!=p and e["status"]=="sampled"]
        entry["cdr"]={"baseline_quarters":len(baselines),"status":"insufficient_baseline"}
        if len(baselines)>=cfg["minimum_baseline_years"]:
            bn,bs=[],[]
            for e in baselines:
                with np.load(root/e["archive"]) as d: bn.append(d["ndvi"]); bs.append(d["nbr"])
            for weights in (cfg["weights"],[0.5,0.5],[0.7,0.3]):
                r=resistance(values["ndvi"],values["nbr"],np.array(bn),np.array(bs),weights,cfg["minimum_baseline_years"],cfg["baseline_ndvi_min"])
                key=f"{weights[0]:.1f}/{weights[1]:.1f}"
                entry["cdr"][key]={z:avg(r,m) for z,m in zones.items()}
                if weights==cfg["weights"]: values["cdr"]=r; entry["cdr"]["status"]="experimental" if np.isfinite(r).any() else "no_eligible_samples"
        render_grid(root/(p+".geojson"),values,a,reverse,mask)
        entry["map"]=p+".geojson"
    json_write(mf,manifest)
if __name__=="__main__": main()
