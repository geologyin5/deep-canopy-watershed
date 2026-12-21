"""Paired Harvey spectral contrasts, spatial-block bootstrap and network distances."""
import argparse, csv, hashlib, html, json
from pathlib import Path
import numpy as np
import shapely
from shapely.geometry import shape
from shapely.ops import transform
from shapely.strtree import STRtree
from pyproj import Transformer
from scripts.collect_watershed import ROOT, json_write
from scripts.collect_satellite import digest
from scripts.landscape_research import config, setup, event_compare, groups
from scripts.reference_study import read_samples

SCALES=(10,20,40)
PRIMARY=20
REPS=1000
SEED=172017
MIN_N=30
MIN_BLOCKS=8
BINS=((0,100),(100,300),(300,1000),(1000,None))
PERIODS=("2016-Q3","2017-Q3","2018-Q3")

def block_ids(shape_,scale):
    r,c=np.indices(shape_)
    return (r//scale)*((shape_[1]+scale-1)//scale)+c//scale

def seed_for(label,scale):
    return int.from_bytes(hashlib.sha256(f"{SEED}:{label}:{scale}".encode()).digest()[:8],"little")

def paired_block_estimates(mask, block, deltas, label, scale, reps=REPS):
    """Cluster resampling of occupied spatial blocks; sample-center-weighted estimand."""
    n=int(mask.sum())
    if n==0:
        return {"n":0,"blocks":0,"status":"no_samples","estimates":[{"mean":None,"lower":None,"upper":None} for _ in deltas]}
    ids,inv=np.unique(block[mask],return_inverse=True)
    counts=np.bincount(inv)
    sums=np.stack([np.bincount(inv,weights=v[mask],minlength=len(ids)) for v in deltas],axis=1)
    means=sums.sum(axis=0)/n
    if n<MIN_N or len(ids)<MIN_BLOCKS:
        return {"n":n,"blocks":int(len(ids)),"status":"insufficient_blocks_or_centers","estimates":[{"mean":float(v),"lower":None,"upper":None} for v in means]}
    rng=np.random.default_rng(seed_for(label,scale))
    draws=[]
    for offset in range(0,reps,100):
        chosen=rng.integers(0,len(ids),size=(min(100,reps-offset),len(ids)))
        den=counts[chosen].sum(axis=1)
        draws.append(sums[chosen].sum(axis=1)/den[:,None])
    q=np.quantile(np.concatenate(draws),[.025,.975],axis=0)
    return {"n":n,"blocks":int(len(ids)),"status":"exploratory_interval","estimates":[{"mean":float(v),"lower":float(lo),"upper":float(hi)} for v,lo,hi in zip(means,q[0],q[1])]}

def distance_grid(mask,a,network,epsg):
    proj=Transformer.from_crs(4326,epsg,always_xy=True).transform
    lines=[]
    for feature in network["features"]:
        geom=shape(feature["geometry"])
        if geom.geom_type not in ("LineString","MultiLineString"): raise ValueError("Unexpected stream geometry")
        if not geom.is_empty: lines.append(transform(proj,geom))
    if not lines: raise ValueError("No archived stream lines")
    r,c=np.nonzero(mask); x,y=a*(c+.5,r+.5)
    pts=shapely.points(x,y)
    tree=STRtree(lines); idx=tree.nearest(pts)
    d=shapely.distance(pts,np.asarray(lines,dtype=object)[idx])
    if not np.isfinite(d).all() or (d<0).any(): raise ValueError("Invalid stream distance")
    result=np.full(mask.shape,np.nan);result[r,c]=d
    return result,len(lines)

def distance_label(lo,hi):
    return f"{lo}–<{hi} m" if hi is not None else f"≥{lo} m"

def build(root=ROOT):
    cfg=config(root); sat,_,a,mask,g,_=setup(root,cfg)
    sp=root/"data/satellite"/cfg["watershed"]; hp=root/"data/harvey"/cfg["watershed"]
    sm=json.loads((sp/"manifest.json").read_text())
    if sm["grid"]!=g: raise ValueError("Satellite sample grid mismatch")
    ds=[read_samples(sp,sm["periods"][p],("all","ndvi","nbr","water"),g["shape"]) for p in PERIODS]
    ok=event_compare(ds)
    if not ok.any(): raise ValueError("No paired dry samples")
    base=hp/"land2016.npz"; lm=json.loads((hp/"land2016.json").read_text())
    fp=hp/"flood2017.npz"; fm=json.loads((hp/"flood2017.json").read_text())
    if lm["grid"]!=g or fm["grid"]!=g or digest(base)!=lm["archive_sha256"] or digest(fp)!=fm["archive_sha256"]: raise ValueError("External evidence grid/checksum mismatch")
    with np.load(base,allow_pickle=False) as d: lc=d["land_cover"]
    with np.load(fp,allow_pickle=False) as d: fc=d["mapped"]
    if list(lc.shape)!=g["shape"] or list(fc.shape)!=g["shape"] or not np.isin(fc,[0,1]).all(): raise ValueError("External evidence shape/classes")
    flood=fc==1
    flow=sp/"flowlines.geojson"
    if digest(flow)!=sm["flowlines_sha256"]: raise ValueError("Stream network checksum mismatch")
    distance,lines=distance_grid(mask,a,json.loads(flow.read_text()),sat["epsg"])
    w=sm["config"]["weights"]
    fields={"NDVI":[d["ndvi"] for d in ds],"NBR":[d["nbr"] for d in ds],"spectral score":[w[0]*d["ndvi"]+w[1]*d["nbr"] for d in ds]}
    names=[]; diffs=[]
    for metric,v in fields.items():
        for label,arr in [("event minus pre",v[1]-v[0]),("following minus event",v[2]-v[1]),("following minus pre",v[2]-v[0])]:
            names.append((metric,label));diffs.append(arr)
    zones={"all cover":ok,**{k:ok&v for k,v in groups(lc,cfg["land_cover"]).items()}}
    rows=[]
    for scale in SCALES:
        blocks=block_ids(mask.shape,scale)
        for cover,zone in zones.items():
            for extent,subset in [("all",zone),("mapped flood extent",zone&flood),("outside or unknown",zone&~flood)]:
                for lo,hi in ([(None,None),*BINS] if cover=="all cover" else [(None,None)]):
                    label="all distances" if lo is None else distance_label(lo,hi)
                    m=subset if lo is None else subset&(distance>=lo)&((distance<hi) if hi is not None else True)
                    result=paired_block_estimates(m,blocks,diffs,f"{cover}/{extent}/{label}",scale)
                    for (metric,change),est in zip(names,result["estimates"]):
                        rows.append({"cover":cover,"extent":extent,"distance":label,"block_m":scale*120,"metric":metric,"contrast":change,"n":result["n"],"blocks":result["blocks"],"status":result["status"],**est})
    out={"periods":PERIODS,"scope":"Same-quarter spectral differences on identical valid dry 120 m centers; 2016 class stratification. CDR baseline not used, no causal attribution or verified ecological recovery. Mapped flood extent is modeled; outside or unknown is not a non-flood control. Distances are straight-line distances to the archived NHDPlus stream lines, not hydraulic connectivity.","bootstrap":{"replicates":REPS,"seed":SEED,"block_sizes_m":[1200,2400,4800],"primary_m":2400,"minimum_centers":MIN_N,"minimum_occupied_blocks":MIN_BLOCKS,"estimator":"sample-center-weighted mean paired contrast; resample occupied non-overlapping spatial blocks with replacement; percentile 95% intervals are exploratory, not population or causal uncertainty; fixed grid origin; no multiple-comparison correction"},"stream_lines":lines,"source_sha256":{"land":lm["archive_sha256"],"flood":fm["archive_sha256"],"flowlines":digest(flow),**{p:sm["periods"][p]["sha256"] for p in PERIODS}},"rows":rows}
    json_write(hp/"spatial-report.json",out)
    with (hp/"spatial-report.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    def cell(v):
        return "—" if v is None else html.escape(f"{v:.5f}" if isinstance(v,float) else str(v))
    def render(rs):
        return "".join("<tr>"+"".join("<td>"+cell(x)+"</td>" for x in [r["cover"],r["extent"],r["distance"],r["contrast"],r["n"],r["blocks"],r["mean"],r["lower"],r["upper"]])+"</tr>" for r in rs)
    primary=[r for r in rows if r["block_m"]==2400 and r["metric"]=="spectral score"]
    selected=[r for r in primary if r["distance"]=="all distances" and r["extent"]=="mapped flood extent"]
    distance_rows=[r for r in primary if r["cover"]=="all cover" and r["distance"]!="all distances"]
    head="<thead><tr><th>2016 cover</th><th>Flood grouping</th><th>Stream distance</th><th>Paired contrast</th><th>Centers</th><th>Blocks</th><th>Mean Δ</th><th>95% lower</th><th>95% upper</th></tr></thead>"
    page=f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Harvey spatial uncertainty | DeepCanopy</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="index.html">← Harvey evidence study</a><h1>Harvey spatial uncertainty and stream proximity</h1><p>{html.escape(out["scope"])}</p><p>{html.escape(out["bootstrap"]["estimator"])}. 1.2, 2.4 and 4.8 km block sensitivity; the tables show the prespecified 2.4 km scale. Intervals withheld if fewer than 30 centers or 8 occupied blocks.</p><section class="panel"><h2>Vegetation response within mapped inundation</h2><div class="table-scroll"><table>{head}<tbody>{render(selected)}</tbody></table></div></section><section class="panel"><h2>Spectral response by distance to mapped streams</h2><div class="table-scroll"><table>{head}<tbody>{render(distance_rows)}</tbody></table></div></section><p><a href="spatial-report.csv">Download all metrics, strata and block-size results (CSV)</a> · <a href="spatial-report.json">Methods and provenance (JSON)</a></p></main></body></html>"""
    (hp/"spatial.html").write_text(page,encoding="utf-8")
    json_write(hp/"spatial-summary.json",{"paired_centers":int(ok.sum()),"stream_lines":lines,"primary_m":2400,"vegetation":selected,"distance":distance_rows,"block_sizes_m":out["bootstrap"]["block_sizes_m"]})
    print("Spatial analysis",len(rows),"rows; paired centers",int(ok.sum()),"; stream lines",lines,flush=True)
    return out

if __name__=="__main__":build()
