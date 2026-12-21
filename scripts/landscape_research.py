"""Versioned categorical land-cover sampling and paired spectral event evidence.

Source data never modifies the CDR archive; grouping is a diagnostic, not a new
CDR formula. All comparisons use the exact same finite centers.
"""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
from urllib.parse import urlparse
import numpy as np
import rasterio
from shapely.geometry import shape, mapping, Polygon
from scripts.collect_satellite import grid, sample_native, digest
from scripts.collect_watershed import ROOT, json_write
from scripts.reference_study import read_samples, season_references, target_resistance

def config(root=ROOT):
    return json.loads((root/"config/landscape-research.json").read_text())

def setup(root,cfg):
    sat=json.loads((root/cfg["satellite_config"]).read_text())
    if sat["watershed"]!=cfg["watershed"]: raise ValueError("Watershed configuration mismatch")
    boundary=root/"data/watersheds"/cfg["watershed"]/"boundary.geojson"
    geom=shape(json.loads(boundary.read_text())["features"][0]["geometry"])
    _,_,reverse,a,mask=grid(sat,geom)
    g={"transform":list(a)[:6],"shape":list(mask.shape),"epsg":sat["epsg"],"n":int(mask.sum())}
    signature=hashlib.sha256(json.dumps({"grid":g,"boundary":digest(boundary),"product":cfg["land_cover"]},sort_keys=True).encode()).hexdigest()
    return sat,reverse,a,mask,g,signature

def archive_manifest(path,cfg,g,signature):
    p=path/"manifest.json"
    m=json.loads(p.read_text()) if p.exists() else {"signature":signature,"grid":g,"years":{},"product":cfg["land_cover"]["product"]}
    if m["signature"]!=signature or m["grid"]!=g: raise ValueError("Land-cover version or grid changed; use a fresh archive")
    return m

def plan(cfg,existing,count,explicit=None):
    lc=cfg["land_cover"]; supported=list(range(lc["first_year"],lc["last_year"]+1))
    if not 0<=count<=4: raise ValueError("Backfill must be 0–4")
    if explicit is not None:
        if explicit not in supported: raise ValueError("Year outside pinned release")
        return [] if str(explicit) in existing else [explicit]
    years=list(dict.fromkeys(lc["priority_years"]+supported))
    return [y for y in years if y in supported and str(y) not in existing][:count]

def read_native(source,sat,a,mask,classes):
    if source.count!=1 or source.crs is None or source.dtypes[0]!="uint8":
        raise ValueError("Unexpected categorical raster schema")
    if abs(source.transform.a-30)>1e-6 or abs(source.transform.e+30)>1e-6 or source.transform.b or source.transform.d:
        raise ValueError("Expected original 30 m north-up NLCD pixels")
    sampled=sample_native(source,sat,a,mask)
    known=np.isin(sampled,list(map(int,classes)))
    unexpected=mask&~known&(sampled!=0)
    if source.nodata is not None: unexpected &= sampled!=source.nodata
    if unexpected.any(): raise ValueError("Unexpected NLCD class codes")
    result=np.where(mask&known,sampled,0).astype("uint8")
    if not result.any(): raise ValueError("No valid land cover in watershed")
    return result

def collect(root,cfg,count,year=None):
    sat,_,a,mask,g,sig=setup(root,cfg)
    path=root/"data/land-cover"/cfg["watershed"]; path.mkdir(parents=True,exist_ok=True)
    m=archive_manifest(path,cfg,g,sig); lc=cfg["land_cover"]
    for y in plan(cfg,m["years"],count,year):
        url=lc["url_template"].format(year=y)
        if urlparse(url).scheme!="https": raise ValueError("HTTPS source required")
        # GDAL range requests read only the watershed window; never a full CONUS mosaic.
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="90",GDAL_HTTP_MAX_RETRY="2"):
            with rasterio.open(url) as src:
                v=read_native(src,sat,a,mask,lc["classes"])
                metadata={"crs":str(src.crs),"transform":list(src.transform)[:6],"shape":[src.height,src.width]}
        dst=path/f"{y}.npz"; np.savez_compressed(dst,land_cover=v)
        m["years"][str(y)]={"archive":dst.name,"sha256":digest(dst),"source":url,"native_grid":metadata,"collected":dt.date.today().isoformat(),"valid_centers":int((v>0).sum())}
        json_write(path/"manifest.json",m)
        print("Collected",y,m["years"][str(y)]["valid_centers"],flush=True)

def load_cover(path,m,y):
    entry=m["years"].get(str(y))
    return read_samples(path,entry,("land_cover",),m["grid"]["shape"])["land_cover"] if entry else None

def groups(v,lc):
    return {k:np.isin(v,c) for k,c in lc["groups"].items()}

def stats(v,lc):
    return {str(k):int((v==int(k)).sum()) for k in lc["classes"]}

def polygons(a,reverse,mask,values,step=5):
    # Non-overlapping 600 m footprints; source pixels remain categorical samples.
    features=[]
    h,w=mask.shape
    for y in range(0,h,step):
        for x in range(0,w,step):
            sl=np.s_[y:min(y+step,h),x:min(x+step,w)]
            if not mask[sl].any(): continue
            v=values[sl]; valid=v[mask[sl]&(v>0)]
            if not valid.size: continue
            codes,n=np.unique(valid,return_counts=True)
            best=codes[n==n.max()]
            points=[reverse(*(a*p)) for p in [(x,y),(x,min(y+step,h)),(min(x+step,w),min(y+step,h)),(min(x+step,w),y),(x,y)]]
            features.append({"type":"Feature","geometry":mapping(Polygon(points)),"properties":{"code":int(best[0]) if len(best)==1 else None,"n":int(valid.size),"dominant_fraction":float(n.max()/valid.size)}})
    return {"type":"FeatureCollection","features":features}

def transition(a,b,lc):
    ok=(a>0)&(b>0); n=int(ok.sum())
    pairs={}
    for x,y in zip(a[ok],b[ok]):
        key=f"{int(x)}>{int(y)}"; pairs[key]=pairs.get(key,0)+1
    return {"n":n,"changed":int((ok&(a!=b)).sum()),"pairs":pairs}

def event_compare(arrays):
    # Strict three-period pairs and zero water in all periods.
    support=np.logical_and.reduce([d["all"]&np.isfinite(d["ndvi"])&np.isfinite(d["nbr"])&np.isfinite(d["water"])&(d["water"]==0) for d in arrays])
    return support

def mean(v,mask):
    return float(v[mask].mean()) if mask.any() else None

def event_record(event,satpath,sm,lcpath,lm,lc,refcfg,output=None,a=None,reverse=None):
    y,q=event["quarter"].split("-"); y=int(y)
    periods=[f"{yr}-{q}" for yr in (y-1,y,y+1)]
    rows=[]; result={**event,"periods":periods,"available":[p for p in periods if sm.get("periods",{}).get(p,{}).get("status")=="sampled"],"status":"waiting_for_three_quarters","rows":rows}
    if len(result["available"])!=3: return result
    arrays=[read_samples(satpath,sm["periods"][p],("ndvi","nbr","water","all"),sm["grid"]["shape"]) for p in periods]
    ok=event_compare(arrays); w=sm["config"]["weights"]
    ref,_ready,_hash=season_references(satpath,sm,refcfg,int(q[-1])) if y-1>=refcfg["evaluation_first_year"] else ({},{},{})
    # Pre-event class only, to avoid conditioning on the outcome.
    cover=load_cover(lcpath,lm,y-1)
    zones={"all":ok}
    if cover is not None: zones.update({k:ok&v for k,v in groups(cover,lc).items() if k in lc["vegetation_groups"]})
    fields={k:[d[k] for d in arrays] for k in ("ndvi","nbr")}
    fields["score"]=[w[0]*a+w[1]*b for a,b in zip(fields["ndvi"],fields["nbr"])]
    if y-1>=refcfg["evaluation_first_year"]:
        for key in ref:
            rs=[target_resistance(d,ref,refcfg,w)[0][key] for d in arrays]
            fields["cdr:"+key]=rs
    for name,zone in zones.items():
        for metric,vs in fields.items():
            support=zone&np.logical_and.reduce([np.isfinite(v) for v in vs])
            rows.append({"group":name,"metric":metric,"n":int(support.sum()),"pre":mean(vs[0],support),"event":mean(vs[1],support),"post":mean(vs[2],support),"event_minus_pre":mean(vs[1]-vs[0],support),"post_minus_event":mean(vs[2]-vs[1],support)})
    if output is not None and ok.any():
        features=[]; h,width=ok.shape
        for i in range(0,h,5):
            for j in range(0,width,5):
                sl=np.s_[i:min(i+5,h),j:min(j+5,width)]; m=ok[sl]
                if not m.any(): continue
                coords=[reverse(*(a*p)) for p in [(j,i),(j,min(i+5,h)),(min(j+5,width),min(i+5,h)),(min(j+5,width),i),(j,i)]]
                props={"n":int(m.sum())}
                for key,vs in fields.items():
                    v=[x[sl] for x in vs]; support=m&np.logical_and.reduce([np.isfinite(x) for x in v])
                    props[key]={"n":int(support.sum()),"pre":mean(v[0],support),"event":mean(v[1],support),"post":mean(v[2],support),"event_minus_pre":mean(v[1]-v[0],support),"post_minus_event":mean(v[2]-v[1],support)}
                features.append({"type":"Feature","geometry":mapping(Polygon(coords)),"properties":props})
        result["map"]=event["id"]+"-event.geojson"
        json_write(output/result["map"],{"type":"FeatureCollection","features":features})
    result["status"]="ready" if ok.any() else "no_common_dry_centers"
    result["source_sha256"]={p:sm["periods"][p]["sha256"] for p in periods}
    result["reference_sha256"]=_hash
    return result

def build(root,cfg,output):
    _,reverse,a,mask,g,sig=setup(root,cfg); lc=cfg["land_cover"]
    path=root/"data/land-cover"/cfg["watershed"]; m=archive_manifest(path,cfg,g,sig)
    sp=root/"data/satellite"/cfg["watershed"]; sf=sp/"manifest.json"
    sm=json.loads(sf.read_text()) if sf.exists() else {}
    if sm and sm["grid"]!=g: raise ValueError("Satellite grid mismatch")
    refcfg=json.loads((root/cfg["reference_config"]).read_text())
    output.mkdir(parents=True,exist_ok=True)
    years=[]; transitions=[]; vegetation=[]; prev=None
    for y in sorted(m["years"],key=int):
        v=load_cover(path,m,y)
        if v.dtype!=np.uint8 or np.any(v[~mask]!=0) or np.any(~np.isin(v,[0]+list(map(int,lc["classes"])))): raise ValueError("Invalid archived land cover")
        geo=polygons(a,reverse,mask,v); fn=f"{y}.geojson"; json_write(output/fn,geo)
        years.append({"year":int(y),"counts":stats(v,lc),"valid":int((v>0).sum()),"map":fn,**m["years"][y]})
        if prev is not None: transitions.append({"from":prev[0],"to":int(y),**transition(prev[1],v,lc)})
        prev=(int(y),v)
    # Fixed pre-target class stratification: same CDR formula and target support.
    for q in range(1,5):
        if not sm: break
        refs,_,_=season_references(sp,sm,refcfg,q)
        if not refs: continue
        for p,e in sorted(sm["periods"].items()):
            y=int(p[:4])
            if p[-1]!=str(q) or y<refcfg["evaluation_first_year"] or e["status"]!="sampled": continue
            cover=load_cover(path,m,y-1)
            if cover is None: continue
            d=read_samples(sp,e,("ndvi","nbr","water","all"),g["shape"])
            individual,common=target_resistance(d,refs,refcfg,sm["config"]["weights"])
            for support,data in (("individual",individual),("common",common)):
                for k,r in data.items():
                    for name,zone in groups(cover,lc).items():
                        if name not in lc["vegetation_groups"]: continue
                        ok=zone&np.isfinite(r)
                        vegetation.append({"quarter":p,"class_year":y-1,"group":name,"reference":k,"support":support,"n":int(ok.sum()),"mean":mean(r,ok),"cover_sha256":m["years"][str(y-1)]["sha256"],"target_sha256":e["sha256"]})
    events=[event_record(e,sp,sm,path,m,lc,refcfg,output,a,reverse) for e in cfg["events"]]
    # Separate service-derived snapshot: display transparently, never add it to
    # the pinned-release archive or use it for cross-year transitions/CDR strata.
    service_years=[]
    harvey=root/"data/harvey"/cfg["watershed"]
    lm=harvey/"land2016.json"; lp=harvey/"land2016.npz"
    if lm.exists():
        meta=json.loads(lm.read_text())
        if meta["grid"]!=g or meta["year"]!=2016 or digest(lp)!=meta["archive_sha256"]:
            raise ValueError("Harvey land-cover source/grid checksum mismatch")
        with np.load(lp,allow_pickle=False) as data:
            v=data["land_cover"]
        if (v.dtype!=np.uint8 or list(v.shape)!=g["shape"] or np.any(v[~mask]!=0)
            or np.any(~np.isin(v,[0]+list(map(int,lc["classes"]))))
            or int((v>0).sum())!=meta["valid_centers"]):
            raise ValueError("Invalid Harvey land-cover snapshot")
        fn="service-2016.geojson"
        json_write(output/fn,polygons(a,reverse,mask,v))
        service_years.append({"year":2016,"counts":stats(v,lc),"valid":meta["valid_centers"],
                              "map":fn,"product":meta["product"],"version":meta["version"],
                              "archive_sha256":meta["archive_sha256"]})
    # New WCS pipeline stores each independently versioned retrieval separately.
    # Keep the original 2016 study snapshot for reproducibility if both exist.
    service_path=root/"data/land-cover-service"/cfg["watershed"]
    service_manifest=service_path/"manifest.json"
    if service_manifest.exists():
        from scripts.land_cover_service import VERSION, read_snapshot
        service=json.loads(service_manifest.read_text())
        if service["grid"]!=g or service["version"]!=VERSION:
            raise ValueError("Unexpected WCS archive provenance")
        for y,entry in sorted(service["years"].items(),key=lambda item:int(item[0])):
            if int(y)==2016 and service_years: continue
            if entry["year"]!=int(y): raise ValueError("WCS year mismatch")
            v=read_snapshot(service_path,entry,mask,g,lc["classes"])
            fn=f"service-{y}.geojson"
            json_write(output/fn,polygons(a,reverse,mask,v))
            service_years.append({"year":int(y),"counts":stats(v,lc),"valid":entry["valid_centers"],
                                  "map":fn,"product":entry["product"],"version":entry["version"],
                                  "source":entry["source"],"archive_sha256":entry["archive_sha256"]})
    service_years.sort(key=lambda e:e["year"])
    flood=None
    fm=harvey/"flood2017.json"; fp=harvey/"flood2017.geojson"
    if fm.exists():
        meta=json.loads(fm.read_text())
        if meta["grid"]!=g or digest(fp)!=meta["map_sha256"]:
            raise ValueError("Harvey flood source/grid checksum mismatch")
        data=json.loads(fp.read_text())
        if data.get("type")!="FeatureCollection" or not data.get("features"):
            raise ValueError("Invalid flood extent")
        json_write(output/"harvey-flood.geojson",data)
        flood={"map":"harvey-flood.geojson","product":meta["product"],
               "mapped_centers":meta["mapped_centers"],"outside_semantics":meta["outside_semantics"]}
    report={"service_years":service_years,"harvey_flood":flood,"grid":g,"land_cover":lc,"years":years,"transitions":transitions,"vegetation":vegetation,"events":events,"satellite_manifest_sha256":digest(sf) if sf.exists() else None}
    json_write(output/"report.json",report)
    print(len(service_years),"separate service snapshots;",len(years),"land cover years;",len(vegetation),"CDR strata;",sum(e["status"]=="ready" for e in events),"ready events")
    return report

def main():
    p=argparse.ArgumentParser(); p.add_argument("--config",type=Path,default=ROOT/"config/landscape-research.json")
    p.add_argument("--collect",action="store_true"); p.add_argument("--backfill",type=int,default=4);p.add_argument("--year",type=int);p.add_argument("--output",type=Path)
    args=p.parse_args();cfg=json.loads(args.config.read_text())
    if args.collect: collect(ROOT,cfg,args.backfill,args.year)
    if args.output: build(ROOT,cfg,args.output)
    if not args.collect and not args.output: p.error("Select --collect or --output")
if __name__=="__main__": main()
