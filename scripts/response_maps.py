"""Archive-only response class, persistent resistance and cumulative deficit maps."""
import json,hashlib
import numpy as np
import rasterio
from rasterio.transform import Affine
from pyproj import Transformer
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.harvey_terrain import geo_context,spectral
from scripts.reference_study import read_samples,reference_config,season_references,target_resistance
from scripts.event_validation import groups_of_events
from scripts.multi_event import periods

REF="ref_1990_1994"; BLOCK=5; NODATA=-9999.
SCOPE=("Exploratory spectral response classifications, not ecological resilience, risk forecasting or hazard exposure maps. "
       "Native systematic 120 m sample centers with valid dry pre/event/following same-quarter observations and positive fixed 1990–1994 seasonal CDR reference. "
       "High resistance = event CDR >=0.95; following-year condition near or above pre = following score minus pre >= -0.05. "
       "This includes stable centers without initial loss; not a measured recovery rate. "
       "Per-event maps include the 2021 Q1 freeze separately; multi-event comparisons use only the five Q3 events on identical complete centers. "
       "Overlapping 2023 drought and 2024 Beryl triplets form one group; no independence assumed. "
       "A group counts as high resistance only if every event in it reaches the threshold. A group counts as deficit if any following-year score is more than 0.05 below its own pre-event score. "
       "Group loss sums the largest positive pre-to-event loss in each group, avoiding double counting overlapping events; this is a diagnostic in score units, not accumulated physical damage. "
       "The display uses 600 m noninterpolated blocks of sample centers, dominant class or count with ties marked mixed; group loss displayed as center mean. "
       "No wall-to-wall area inference; missing centers are masked. Fixed threshold sensitivity is descriptive, not tuned.")
CLASSES={1:"High CDR · near/above pre",2:"Low CDR · near/above pre",3:"High CDR · lingering deficit",4:"Low CDR · lingering deficit"}

def classify(r,pre,post,rthr=.95,dtol=.05):
    valid=np.isfinite(r)&np.isfinite(pre)&np.isfinite(post)
    high=r>=rthr;near=post-pre>=-dtol
    return np.where(valid,np.where(near,np.where(high,1,2),np.where(high,3,4)),np.nan)

def group_metrics(events,groups_,rthr=.95,dtol=.05):
    """Require all named Q3 event triplets, not just some, at each center."""
    valid=np.logical_and.reduce([np.isfinite(v) for e in events.values() for v in e])
    high=[];deficit=[];loss=[]
    for group in groups_:
        vals=[events[k] for k in group]
        high.append(np.logical_and.reduce([r>=rthr for r,pre,cur,post in vals]))
        deficit.append(np.logical_or.reduce([post-pre < -dtol for r,pre,cur,post in vals]))
        loss.append(np.maximum.reduce([np.maximum(pre-cur,0) for r,pre,cur,post in vals]))
    return {"high_groups":np.where(valid,np.sum(high,axis=0),np.nan),
            "deficit_groups":np.where(valid,np.sum(deficit,axis=0),np.nan),
            "group_loss":np.where(valid,np.sum(loss,axis=0),np.nan)}

def dominant(v):
    if not v.size:return None,0,None
    codes,n=np.unique(v.astype(int),return_counts=True);best=codes[n==n.max()]
    return (int(best[0]) if len(best)==1 else None),int(v.size),float(n.max()/v.size)

def summary(a,categorical=True):
    v=a[np.isfinite(a)]
    if categorical:
        codes,n=np.unique(v.astype(int),return_counts=True)
        return {"n":int(v.size),"counts":{str(int(k)):int(j) for k,j in zip(codes,n)}}
    return {"n":int(v.size),"mean":float(v.mean()) if v.size else None,"max":float(v.max()) if v.size else None}

def geo(grid,mask,layers):
    af=Affine(*grid["transform"]);rev=Transformer.from_crs(grid["epsg"],4326,always_xy=True)
    h,w=mask.shape;features=[]
    for r in range(0,h,BLOCK):
        for c in range(0,w,BLOCK):
            r2,c2=min(h,r+BLOCK),min(w,c+BLOCK);sl=np.s_[r:r2,c:c2];z=mask[sl]
            if not z.any():continue
            props={"block_id":f"r{r:04d}_c{c:04d}","candidate_n":int(z.sum())}
            for k,v in layers.items():
                data=v[sl][z&np.isfinite(v[sl])]
                if not data.size:continue
                if k=="group_loss":
                    props[k]=float(data.mean());props[k+"_n"]=int(data.size)
                else:
                    code,n,share=dominant(data);props[k]=code;props[k+"_n"]=n;props[k+"_dominant_fraction"]=share
            if len(props)==2:continue
            ring=[list(rev.transform(*(af*p))) for p in [(c,r),(c2,r),(c2,r2),(c,r2),(c,r)]]
            if sum(p[0]*q[1]-q[0]*p[1] for p,q in zip(ring,ring[1:]))<0:ring.reverse()
            features.append({"type":"Feature","geometry":{"type":"Polygon","coordinates":[ring]},"properties":props})
    return {"type":"FeatureCollection","features":features}

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,_=geo_context(root);rc=reference_config(root);w=sm["config"]["weights"]
    out=root/"data/response-maps"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True);refs={};source={};refsource={};ready={};layers={};records=[];sens=[]
    for e in cfg["events"]:
        eid=e["id"];p=periods(e);q=int(p[0][-1]);record={"event":eid,"title":e["title"],"periods":p,"status":"missing archive"}
        records.append(record)
        if q not in refs:
            r,_,h=season_references(sp,sm,rc,q);refs[q]=r.get(REF);refsource.update(h)
        if refs[q] is None:record["status"]="reference pending";continue
        if any(sm["periods"].get(k,{}).get("status")!="sampled" for k in p):continue
        arrays=[]
        for k in p:
            entry=sm["periods"][k];source[k]=entry["sha256"];arrays.append(read_samples(sp,entry,("all","ndvi","nbr","water"),g["shape"]))
        pre,cur,post=[spectral(d,w) for d in arrays]
        r=target_resistance(arrays[1],{REF:refs[q]},rc,w)[0][REF]
        ok=mask&np.isfinite(r)&np.isfinite(pre)&np.isfinite(cur)&np.isfinite(post)
        fields=tuple(np.where(ok,v,np.nan) for v in (r,pre,cur,post));ready[eid]=fields
        l="event_"+eid;layers[l]=classify(fields[0],fields[1],fields[3])
        record.update(status="ready" if ok.any() else "no eligible centers",layer=l,**summary(layers[l]))
        for rthr,dtol in ((.90,.05),(.95,.025),(.95,.05),(.95,.10),(.98,.05)):
            sens.append({"event":eid,"resistance_threshold":rthr,"deficit_tolerance":dtol,**summary(classify(fields[0],fields[1],fields[3],rthr,dtol))})
    q3=[e for e in cfg["events"] if e["quarter"].endswith("Q3")];groups_=[[e["id"] for e in gg] for gg in groups_of_events(q3)]
    cohort={"groups":groups_,"status":"waiting for all five Q3 events","counts":{}}
    if all(e["id"] in ready for e in q3):
        qdata={e["id"]:ready[e["id"]] for e in q3};m=group_metrics(qdata,groups_);layers.update(m)
        cohort.update(status="ready" if np.isfinite(m["high_groups"]).any() else "no common support",counts={k:summary(v,k!="group_loss") for k,v in m.items()})
        for rthr,dtol in ((.90,.05),(.95,.025),(.95,.05),(.95,.10),(.98,.05)):
            v=group_metrics(qdata,groups_,rthr,dtol)
            sens.append({"event":"all-Q3-grouped","resistance_threshold":rthr,"deficit_tolerance":dtol,"metrics":{k:summary(a,k!="group_loss") for k,a in v.items()}})
    if not layers:raise ValueError("No valid archived map layers")
    geoout=out/"response-blocks.geojson";geoout.write_text(json.dumps(geo(g,mask,layers),allow_nan=False,separators=(",",":"))+"\n",encoding="utf-8")
    raster=out/"response-centers.tif";height,width=g["shape"]
    with rasterio.open(raster,"w",driver="GTiff",height=height,width=width,count=len(layers),dtype="float32",crs=f"EPSG:{g['epsg']}",transform=Affine(*g["transform"]),nodata=NODATA,compress="deflate",predictor=3,tiled=True,blockxsize=128,blockysize=128) as dst:
        dst.update_tags(method="120m systematic sample centers; not raster area coverage",reference=REF,scope=SCOPE)
        for i,(k,v) in enumerate(layers.items(),1):
            dst.write(np.where(np.isfinite(v),v,NODATA).astype("float32"),i);dst.set_band_description(i,k)
    report={"scope":SCOPE,"reference":REF,"classes":CLASSES,"events":records,"cohort":cohort,"sensitivity":sens,"grid":g,"block_samples":BLOCK,"geojson":geoout.name,"geotiff":raster.name,
            "bands":[{"band":i,"layer":k} for i,k in enumerate(layers,1)],"source_sha256":{"landsat":source,"reference":refsource,"geojson":digest(geoout),"geotiff":digest(raster)}}
    json_write(out/"manifest.json",report)
    print("Response maps:",len(layers),"layers; Q3 groups:",len(groups_),"common centers:",cohort["counts"].get("high_groups",{}).get("n"),flush=True)
    return report

if __name__=="__main__":build()
