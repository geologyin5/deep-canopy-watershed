"""Bounded 3DEP terrain snapshot and matched Harvey landscape diagnostics."""
import argparse, csv, datetime as dt, hashlib, html, json, math, warnings
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
import numpy as np
import rasterio
from rasterio.io import MemoryFile
from rasterio.transform import from_origin, rowcol
import shapely
from shapely.geometry import shape
from shapely.ops import transform
from shapely.strtree import STRtree
from pyproj import Transformer
from scripts.collect_watershed import ROOT, json_write
from scripts.collect_satellite import digest
from scripts.landscape_research import config, setup, event_compare, groups
from scripts.reference_study import read_samples, reference_config, season_references, target_resistance
from scripts.harvey_spatial import paired_block_estimates, block_ids, distance_grid

SERVICE="https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer"
STEP=30
PAD=1200
MAX_BYTES=48*1024*1024
HIST=tuple(f"{y}-Q3" for y in range(1990,2017))
EVENT=("2016-Q3","2017-Q3","2018-Q3")
RECOVERY=tuple(f"{y}-Q3" for y in range(2018,2024))
MIN_HIST=5
SCOPE=("USGS 3DEP contemporary multi-resolution bare-earth DEM, exported on a 30 m UTM grid; "
       "not a dated 2017 terrain survey. Slope is a centered finite-difference gradient at 30 m. "
       "Relative stream elevation is the difference from the DEM at the geometrically closest archived NHDPlus line; "
       "it is signed, not flow-routed HAND, inundation depth, hydraulic connectivity or a delineated floodplain. "
       "Negative values are retained. Outside mapped FEMA extent is unknown, not a confirmed dry control.")
HIST_SCOPE=("Historical variability uses available pre-2017 Q3 dry spectral scores at each center, "
            "minimum five valid years; sample standard deviation (ddof=1). Not a complete historical reference, "
            "not a standardized z-test, and sensor/land-cover changes may contribute. "
            "Change percentile uses only consecutive archived historical year pairs valid at that center.")
def geo_context(root):
    cfg=config(root); sat,_,a,mask,g,_=setup(root,cfg)
    sp=root/"data/satellite"/cfg["watershed"]; hp=root/"data/harvey"/cfg["watershed"]
    sm=json.loads((sp/"manifest.json").read_text())
    flow=sp/"flowlines.geojson"
    if sm["grid"]!=g or digest(flow)!=sm["flowlines_sha256"]: raise ValueError("Sample grid or flowline checksum mismatch")
    return cfg,sat,a,mask,g,sp,hp,sm,json.loads(flow.read_text())

def dem_query(a,mask,epsg):
    h,w=mask.shape
    x0=a.c-PAD-STEP/2;y1=a.f+PAD+STEP/2;x1=a.c+w*a.a+PAD-STEP/2;y0=a.f+h*a.e-PAD+STEP/2
    width=int(round((x1-x0)/STEP));height=int(round((y1-y0)/STEP))
    if not (0<width<=8000 and 0<height<=8000): raise ValueError("DEM request exceeds service dimensions")
    at=from_origin(x0,y1,STEP,STEP)
    params={"bbox":f"{x0},{y0},{x1},{y1}","bboxSR":epsg,"imageSR":epsg,
            "size":f"{width},{height}","format":"tiff","pixelType":"F32","interpolation":"RSP_BilinearInterpolation",
            "renderingRule":json.dumps({"rasterFunction":"None"}),"f":"image"}
    return SERVICE+"/exportImage?"+urlencode(params),at,(height,width)

def get_dem(url,at,dims,epsg):
    with urlopen(url,timeout=120) as response:
        raw=response.read(MAX_BYTES+1)
    if len(raw)>MAX_BYTES: raise ValueError("DEM exceeds download cap")
    with MemoryFile(raw) as mem,mem.open() as ds:
        if ds.count!=1 or ds.dtypes[0] not in ("float32","float64") or ds.crs is None or ds.crs.to_epsg()!=epsg or (ds.height,ds.width)!=dims or not ds.transform.almost_equals(at,precision=.01):
            raise ValueError("Unexpected 3DEP numeric raster schema or transform")
        z=ds.read(1,masked=True).astype("float32").filled(np.nan)
    z[(z< -100)|(z>3000)]=np.nan
    return z,hashlib.sha256(raw).hexdigest()

def sample_dem(z,at,x,y):
    rr,cc=rowcol(at,x,y);rr=np.asarray(rr);cc=np.asarray(cc)
    ok=(rr>=0)&(cc>=0)&(rr<z.shape[0])&(cc<z.shape[1])
    v=np.full(rr.shape,np.nan,dtype=np.float32);v[ok]=z[rr[ok],cc[ok]]
    return v

def gradients(z,step=STEP):
    dx=(z[1:-1,2:]-z[1:-1,:-2])/(2*step)
    dy=(z[2:,1:-1]-z[:-2,1:-1])/(2*step)
    out=np.full(z.shape,np.nan,dtype=np.float32)
    out[1:-1,1:-1]=np.where(np.isfinite(z[1:-1,1:-1]),np.degrees(np.arctan(np.hypot(dx,dy))),np.nan)
    return out

def collect(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root)
    dst=hp/"terrain.npz";mp=hp/"terrain-source.json"
    if dst.exists() and mp.exists():
        m=json.loads(mp.read_text())
        if m["grid"]!=g or m["flowlines_sha256"]!=sm["flowlines_sha256"] or m["archive_sha256"]!=digest(dst): raise ValueError("Terrain cache checksum/grid mismatch")
        print("Verified existing terrain archive",flush=True);return m
    url,at,dims=dem_query(a,mask,sat["epsg"])
    z,raw_sha=get_dem(url,at,dims,sat["epsg"])
    r,c=np.nonzero(mask);x,y=a*(c+.5,r+.5)
    elevation=sample_dem(z,at,x,y);slope=sample_dem(gradients(z),at,x,y)
    proj=Transformer.from_crs(4326,sat["epsg"],always_xy=True).transform
    lines=np.asarray([transform(proj,shape(f["geometry"])) for f in network["features"] if not shape(f["geometry"]).is_empty],dtype=object)
    if not len(lines):raise ValueError("No network")
    pts=shapely.points(x,y);idx=STRtree(lines).nearest(pts)
    nearest=shapely.get_point(shapely.shortest_line(pts,lines[idx]),1)
    streamz=sample_dem(z,at,shapely.get_x(nearest),shapely.get_y(nearest))
    values={"elevation_m":elevation,"slope_deg":slope,"relative_stream_elevation_m":elevation-streamz,
            "stream_distance_m":shapely.distance(pts,lines[idx]).astype("float32")}
    counts={k:int(np.isfinite(v).sum()) for k,v in values.items()}
    if counts["elevation_m"]<.8*len(r) or counts["slope_deg"]<.8*len(r): raise ValueError("3DEP missing over >20% of watershed centers")
    if np.nanmax(elevation)-np.nanmin(elevation)<1: raise ValueError("Implausibly constant terrain")
    arrays={}
    for k,v in values.items():
        f=np.full(mask.shape,np.nan,dtype=np.float32);f[r,c]=v;arrays[k]=f
    np.savez_compressed(dst,**arrays)
    m={"product":"USGS 3DEP dynamic bare-earth elevation service","source":url,"service":SERVICE,
       "retrieved_utc":dt.datetime.now(dt.timezone.utc).isoformat(),"grid":g,"export_grid":{"transform":list(at)[:6],"shape":list(dims),"epsg":sat["epsg"]},
       "source_raster_sha256":raw_sha,"archive_sha256":digest(dst),"flowlines_sha256":sm["flowlines_sha256"],"valid_centers":counts,"scope":SCOPE}
    json_write(mp,m);print("Terrain centers",counts,flush=True);return m

def spectral(d,weights):
    ok=d["all"]&np.isfinite(d["ndvi"])&np.isfinite(d["nbr"])&np.isfinite(d["water"])&(d["water"]==0)
    return np.where(ok,weights[0]*d["ndvi"]+weights[1]*d["nbr"],np.nan)

def history_stats(history,shape_):
    if not history:
        return np.zeros(shape_,dtype=int),np.full(shape_,np.nan),np.full(shape_,np.nan),[]
    stack=np.stack(list(history.values()))
    n=np.isfinite(stack).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        mean=np.nanmean(stack,axis=0);sd=np.nanstd(stack,axis=0,ddof=1)
    changes=[history[f"{y}-Q3"]-history[f"{y-1}-Q3"] for y in range(1991,2017) if f"{y}-Q3" in history and f"{y-1}-Q3" in history]
    return n,np.where(n>=MIN_HIST,mean,np.nan),np.where(n>=MIN_HIST,sd,np.nan),changes

def bin_masks(v,edges):
    for lo,hi in zip(edges[:-1],edges[1:]):
        label=f"{lo:g} to <{hi:g}"
        yield label,np.isfinite(v)&(v>=lo)&(v<hi)

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root)
    tm=json.loads((hp/"terrain-source.json").read_text());dst=hp/"terrain.npz"
    if tm["grid"]!=g or tm["flowlines_sha256"]!=sm["flowlines_sha256"] or digest(dst)!=tm["archive_sha256"]:raise ValueError("Terrain provenance mismatch")
    with np.load(dst,allow_pickle=False) as f:terrain={k:f[k] for k in f.files}
    if any(v.shape!=mask.shape for v in terrain.values()):raise ValueError("Terrain sample shape")
    lm=json.loads((hp/"land2016.json").read_text());fm=json.loads((hp/"flood2017.json").read_text())
    if lm["grid"]!=g or fm["grid"]!=g or digest(hp/"land2016.npz")!=lm["archive_sha256"] or digest(hp/"flood2017.npz")!=fm["archive_sha256"]:raise ValueError("Land/flood provenance mismatch")
    with np.load(hp/"land2016.npz",allow_pickle=False) as f:lc=f["land_cover"]
    with np.load(hp/"flood2017.npz",allow_pickle=False) as f:flood=f["mapped"]==1
    if lc.shape!=mask.shape or flood.shape!=mask.shape:raise ValueError("Land/flood shape")
    entries=sm["periods"];weights=sm["config"]["weights"];sources={}
    def load(p):
        e=entries.get(p,{})
        if e.get("status")!="sampled":return None
        sources[p]=e["sha256"]
        return read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"])
    ds=[load(p) for p in EVENT]
    if any(d is None for d in ds):raise ValueError("Missing Harvey event quarters")
    ok=event_compare(ds);pre,event,post=[spectral(d,weights) for d in ds]
    history={}
    for p in HIST:
        d=load(p)
        if d is not None:history[p]=spectral(d,weights)
    n,mean,sd,changes=history_stats(history,mask.shape)
    delta=event-pre
    count=np.zeros(mask.shape,dtype=int);more=np.zeros(mask.shape,dtype=int)
    for v in changes:
        finite=np.isfinite(v)&np.isfinite(delta)
        count+=finite;more+=finite&(np.abs(v)>=np.abs(delta))
    empirical=np.divide(more,count,out=np.full(mask.shape,np.nan),where=count>=5)
    hist_arrays={"historical_sd":sd,"event_minus_historical_mean":event-mean,"historical_absolute_change_exceedance_fraction":empirical}
    blocks=block_ids(mask.shape,20); rows=[]
    def estimate(section,group,extent,subset,metrics):
        for name,value in metrics.items():
            m=subset&np.isfinite(value)
            res=paired_block_estimates(m,blocks,[value],f"{section}/{group}/{extent}/{name}",20)
            rows.append({"section":section,"group":group,"extent":extent,"metric":name,"n":res["n"],"blocks":res["blocks"],"status":res["status"],**res["estimates"][0]})
    contrasts={"2017 minus 2016":delta,"2018 minus 2017":post-event,"2018 minus 2016":post-pre}
    edges={"elevation_m":(-math.inf,2,5,10,20,math.inf),"slope_deg":(0,0.5,1,2,5,math.inf),"relative_stream_elevation_m":(-math.inf,0,2,5,10,math.inf)}
    zones={"all":ok,"mapped flood extent":ok&flood,"outside or unknown":ok&~flood}
    for key,bins in edges.items():
        for name,part in bin_masks(terrain[key],bins):
            for extent,subset in zones.items():estimate(key,name,extent,subset&part,contrasts)
    cover_groups={k:v for k,v in groups(lc,cfg["land_cover"]).items() if k in cfg["land_cover"]["vegetation_groups"]}
    for cover,part in {"all cover":mask,**cover_groups}.items():
        for extent,subset in zones.items():estimate("historical variability",cover,extent,subset&part,hist_arrays)
    # Cohort is identical across every available recovery date; missing dates remain explicit.
    recovery={EVENT[0]:pre,EVENT[1]:event}
    for p in RECOVERY:
        d=load(p)
        if d is not None:recovery[p]=spectral(d,weights)
    cohort=ok&np.logical_and.reduce([np.isfinite(v) for v in recovery.values()])
    for cover,part in {"all cover":mask,**cover_groups}.items():
        for extent,subset in zones.items():estimate("trajectory",cover,extent,subset&part&cohort,{p:v for p,v in recovery.items()})
    # Official reference windows only once complete; no provisional CDR presented as validated.
    rc=reference_config(root);refs,readiness,refhash=season_references(sp,sm,rc,3);sources.update(refhash)
    for ref in refs:
        v=[target_resistance(d,{ref:refs[ref]},rc,weights)[0][ref] for d in ds]
        common=ok&np.logical_and.reduce([np.isfinite(x) for x in v])
        for cover,part in cover_groups.items():
            for extent,subset in zones.items():estimate("CDR "+ref,cover,extent,subset&part&common,{p:x for p,x in zip(EVENT,v)})
    report={"scope":SCOPE,"history_scope":HIST_SCOPE,"paired_centers":int(ok.sum()),"terrain":tm,"history_periods":list(history),
            "historical_minimum":MIN_HIST,"historical_eligible_centers":int((ok&np.isfinite(sd)).sum()),"historical_change_eligible_centers":int((ok&np.isfinite(empirical)).sum()),
            "recovery_periods":list(recovery),"missing_recovery_periods":[p for p in RECOVERY if p not in recovery],"recovery_common_centers":int(cohort.sum()),
            "reference_readiness":readiness,"source_sha256":{"landsat":sources,"land":lm["archive_sha256"],"flood":fm["archive_sha256"]},
            "uncertainty":"1000 occupied-block bootstrap replicates at 2.4 km; 95% exploratory percentile intervals; no adjustment for multiple comparisons or causal claims.",
            "rows":rows}
    json_write(hp/"terrain-report.json",report)
    with (hp/"terrain-report.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    def fmt(v):return "—" if v is None else html.escape(f"{v:.4f}" if isinstance(v,float) else str(v))
    def table(rs):
        keys=("section","group","extent","metric","n","blocks","mean","lower","upper")
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+k+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+fmt(r[k])+'</td>' for k in keys)+'</tr>' for r in rs)+'</tbody></table></div>'
    sections=[("Terrain and Harvey contrasts",[r for r in rows if r["section"] in edges and r["extent"]=="mapped flood extent"]),
              ("Pre-2017 variability",[r for r in rows if r["section"]=="historical variability" and r["extent"]=="mapped flood extent"]),
              ("Matched recovery trajectory",[r for r in rows if r["section"]=="trajectory" and r["extent"]=="mapped flood extent"]),
              ("Reference-eligible CDR by vegetation",[r for r in rows if r["section"].startswith("CDR") and r["extent"]=="mapped flood extent"])]
    body="".join("<section class='panel'><h2>"+title+"</h2>"+(table(rs) if rs else "<p>Awaiting reference coverage.</p>")+"</section>" for title,rs in sections)
    page=f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Harvey terrain and recovery | DeepCanopy</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../landscape.html">Landscape research</a><h1>Harvey terrain, variability and recovery</h1><p>{html.escape(SCOPE)}</p><p>{html.escape(HIST_SCOPE)}</p><p>{html.escape(report['uncertainty'])}</p><p>Matched event centers: {int(ok.sum()):,}. Historical eligible centers: {report['historical_eligible_centers']:,}. Recovery common centers: {int(cohort.sum()):,}.</p><p>Available historical periods: {html.escape(', '.join(history))}. Recovery periods not collected: {html.escape(', '.join(report['missing_recovery_periods'])) or 'none'}.</p><p><a href="terrain-report.csv">All strata and intervals (CSV)</a> · <a href="terrain-report.json">Methods and source checksums (JSON)</a> · <a href="terrain.npz">Terrain sample arrays (NPZ)</a> · <a href="terrain-source.json">Terrain grid and provenance</a></p>{body}</main></body></html>"""
    (hp/"terrain.html").write_text(page,encoding="utf-8")
    json_write(hp/"terrain-summary.json",{k:report[k] for k in ("paired_centers","historical_eligible_centers","historical_change_eligible_centers","history_periods","recovery_periods","missing_recovery_periods","recovery_common_centers","reference_readiness")}|{"terrain_valid":tm["valid_centers"],"elevation_bins":[r for r in rows if r["section"]=="elevation_m" and r["extent"]=="mapped flood extent" and r["metric"]=="2017 minus 2016"]})
    print("Landscape report",len(rows),"rows; history",list(history),"recovery common",int(cohort.sum()),flush=True)
    return report
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--collect",action="store_true");p.add_argument("--report",action="store_true");args=p.parse_args()
    if not (args.collect or args.report):p.error("choose --collect and/or --report")
    if args.collect:collect()
    if args.report:build()
