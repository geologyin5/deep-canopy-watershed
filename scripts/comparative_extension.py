"""Disturbance-specific archive diagnostics, Harvey independent imagery discovery, Amazon pilot."""
import argparse,csv,datetime as dt,hashlib,html,json
from urllib.request import Request,urlopen
from urllib.parse import urlencode,urljoin
import numpy as np
from shapely.geometry import shape,Polygon
from pyproj import Transformer
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.harvey_terrain import geo_context,spectral,history_stats
from scripts.harvey_model import design_ridge,splits,metrics
from scripts.harvey_spatial import block_ids,paired_block_estimates
from scripts.ecological_memory import prior_events
from scripts.memory_transfer import memory_arrays
from scripts.multi_event import periods
from scripts.reference_study import read_samples
from scripts.landscape_research import groups

TYPES={"ike-2008":"storm","drought-2011":"drought","harvey-2017":"storm","freeze-2021":"freeze","drought-2023":"drought","beryl-2024":"storm"}
AMAZON_REF="746269df29f66ffa6c51472a70c2be278ecc9d0d"
AMAZON_EVENTS={2005:"drought",2009:"flood",2010:"drought",2012:"flood",2014:"flood",2016:"drought (2015–16)",2021:"flood",2023:"drought"}
AMAZON_SOURCES=["https://www.theamazonwewant.org/wp-content/uploads/2021/08/Chapter-5-in-Brief-Final.pdf","https://horizon.documentation.ird.fr/exl-doc/pleins_textes/2024-07/010090979.pdf"]
NAIP="https://planetarycomputer.microsoft.com/api/stac/v1/collections/naip/items"
def fetch(url,limit=12_000_000):
    with urlopen(Request(url,headers={"User-Agent":"BayouWatch research/1.0","Accept":"application/json"}),timeout=25) as r:data=r.read(limit+1)
    if len(data)>limit:raise ValueError("Response cap exceeded")
    return json.loads(data),hashlib.sha256(data).hexdigest()

def write_csv(path,rows,keys):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def context(root):
    cfg,sat,a,mask,g,sp,hp,sm,net=geo_context(root)
    return cfg,sat,a,mask,g,sp,hp,sm
def cover2016(hp,g):
    m=json.loads((hp/"land2016.json").read_text());p=hp/"land2016.npz"
    if m["grid"]!=g or digest(p)!=m["archive_sha256"]:raise ValueError("Land cover checksum mismatch")
    with np.load(p,allow_pickle=False) as f:v=f["land_cover"]
    return v,m["archive_sha256"]
def type_features(priors,triples,ages,half):
    out=[]
    for kind in ("storm","drought"):
        idx=[i for i,e in enumerate(priors) if TYPES[e["id"]]==kind]
        if not idx:raise ValueError("Both prior disturbance types required")
        out.extend(memory_arrays([triples[i] for i in idx],[ages[i] for i in idx],half))
    return out
def hazard(root,out):
    cfg,sat,a,mask,g,sp,hp,sm=context(root);events=cfg["events"];w=sm["config"]["weights"];cache={};source={}
    tm=json.loads((hp/"terrain-source.json").read_text())
    if tm["grid"]!=g or tm["flowlines_sha256"]!=sm["flowlines_sha256"] or digest(hp/"terrain.npz")!=tm["archive_sha256"]:raise ValueError("Terrain provenance")
    with np.load(hp/"terrain.npz",allow_pickle=False) as f:t={k:f[k] for k in f.files}
    def score(p):
        if p not in cache:
            e=sm["periods"].get(p,{})
            if e.get("status")!="sampled":return None
            source[p]=e["sha256"];cache[p]=spectral(read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"]),w)
        return cache[p]
    plans=[];rows=[]
    for e in events:
        eid=e["id"];p=periods(e);y=int(e["quarter"][:4]);q=int(e["quarter"][-1]);prior=prior_events(e,events)
        rec={"event":eid,"type":TYPES[eid],"earlier":[x["id"] for x in prior],"status":"pending"};plans.append(rec)
        if {TYPES[x["id"]] for x in prior}!={"storm","drought"}:rec["status"]="both prior types not available";continue
        pre,cur=score(p[0]),score(p[1]);tr=[[score(k) for k in periods(z)] for z in prior]
        if pre is None or cur is None or any(v is None for z in tr for v in z):rec["status"]="missing archive";continue
        ages=[y-int(z["quarter"][:4]) for z in prior]
        hist={k:v for yr in range(1990,y-1) if (v:=score(k:=f"{yr}-Q{q}")) is not None}
        _,hm,sd,_=history_stats(hist,mask.shape)
        base=[pre,t["elevation_m"],t["slope_deg"],t["relative_stream_elevation_m"],np.log1p(t["stream_distance_m"]),hm,sd]
        for half in (None,2):
            allf=base+memory_arrays(tr,ages,half)+type_features(prior,tr,ages,half)
            ok=mask&np.isfinite(cur)&np.logical_and.reduce([np.isfinite(v) for v in allf]);r,c=np.nonzero(ok)
            if not len(r):continue
            X=np.stack([v[ok] for v in allf],axis=1);Y=(cur-pre)[ok]
            models={"training mean":[],"baseline":list(range(7)),"pooled memory":list(range(10)),"type-specific memory":list(range(7))+list(range(10,16))}
            rec["status"]="ready";rec["centers"]=int(ok.sum())
            for axis,buf in (("east-west",10),("north-south",20)):
                coord=c if axis=="east-west" else r;span=mask.shape[1] if axis=="east-west" else mask.shape[0];ref=np.full(len(Y),np.nan);pred={k:ref.copy() for k in models}
                for _,train,test in splits(coord,span,buf):
                    if train.sum()<100 or test.sum()<30:continue
                    ref[test]=Y[train].mean()
                    for k,cols in models.items():pred[k][test]=design_ridge(X[:,cols],Y,train,test)
                tag={"event":eid,"type":TYPES[eid],"half_life":"none" if half is None else str(half),"axis":axis,"n":int(np.isfinite(ref).sum())}
                if not np.isfinite(ref).all():rows.append({**tag,"model":"all","status":"incomplete_folds","rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_pooled":None});continue
                res={k:metrics(Y,v,ref) for k,v in pred.items()}
                for k,v in res.items():rows.append({**tag,"model":k,"status":"evaluated",**v,"rmse_change_vs_pooled":v["rmse"]-res["pooled memory"]["rmse"]})
    scope="Same-event spatial holdouts only, no independent unseen type inference. Regional event labels, not local physical exposure. Strictly earlier nonoverlapping same-season triples, complete-case observations. Both prior storm and drought represented; pooled versus separate burden, deficit and decline count, fixed unweighted and two-year weights. Extra parameters are tested out of space but few named events prevent estimating separate universal decay constants. No causal biological memory claim."
    json_write(out/"hazard.json",{"scope":scope,"plans":plans,"models":rows,"source_sha256":{"landsat":source,"terrain":tm["archive_sha256"]}})
    write_csv(out/"hazard.csv",rows,["event","type","half_life","axis","n","model","status","rmse","mae","skill_vs_training_mean","rmse_change_vs_pooled"])
    print("Hazard diagnostics:",len(rows),flush=True)

def search_naip(bbox,start,end):
    address=NAIP+"?"+urlencode({"bbox":",".join(map(str,bbox)),"datetime":start+"T00:00:00Z/"+end+"T23:59:59Z","limit":100})
    items={};sources=[]
    for _ in range(15):
        obj,h=fetch(address);sources.append({"url":address,"sha256":h})
        for it in obj["features"]:
            if it.get("collection")!="naip":raise ValueError("Unexpected collection")
            items[it["id"]]=it
        nexts=[x for x in obj.get("links",[]) if x["rel"]=="next"]
        if not nexts:return list(items.values()),sources
        if len(nexts)!=1 or nexts[0].get("method","GET")!="GET":raise ValueError("Unknown pagination")
        address=urljoin(address,nexts[0]["href"])
        if not address.startswith("https://planetarycomputer.microsoft.com/api/stac/"):raise ValueError("Unexpected host")
    raise ValueError("Catalogue page limit")
def pair_candidates(samples,items):
    prepared=[]
    for i in items:
        date=i.get("properties",{}).get("datetime")
        if not date or not i.get("geometry"):continue
        d=dt.date.fromisoformat(date[:10]);foot=shape(i["geometry"])
        if not foot.is_valid:continue
        prepared.append((d,foot,i))
    event=dt.date(2017,8,25)
    for s in samples:
        polygon=Polygon(s["footprint"]);before=[];after=[]
        for d,foot,i in prepared:
            if foot.covers(polygon):
                if d<event:before.append((d,i))
                else:after.append((d,i))
        pairs=[]
        for a,i in before:
            for b,j in after:
                days=abs(a.timetuple().tm_yday-b.timetuple().tm_yday);season=min(days,366-days)
                if season<=60:pairs.append((abs((event-a).days)+abs((b-event).days),season,a,b,i["id"],j["id"],i,j))
        if not pairs:s["status"]="no season-matched full-footprint pair in returned catalogue";continue
        _,season,a,b,_,_,i,j=min(pairs,key=lambda v:v[:6])
        def info(d,it):
            return {"id":it["id"],"date":str(d),"gsd":it["properties"].get("gsd"),"item_url":NAIP+"/"+it["id"]}
        s.update({"status":"catalogue pair (not visually checked)","before":info(a,i),"after":info(b,j),"season_offset_days":season})
    return samples

def imagery(root,out):
    cfg,sat,a,mask,g,sp,hp,sm=context(root);lc=cfg["land_cover"]
    cover,checksum=cover2016(hp,g);w=sm["config"]["weights"];src={}
    eligible=mask.copy()
    for p in ("2016-Q3","2017-Q3","2018-Q3"):
        e=sm["periods"][p];src[p]=e["sha256"];eligible&=np.isfinite(spectral(read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"]),w))
    tr=Transformer.from_crs(sat["epsg"],4326,always_xy=True);blocks=block_ids(mask.shape,20);used=set();rng=np.random.default_rng(20261221);samples=[]
    # Fixed sample roster; no outcome magnitudes or aerial availability used for selection.
    for name,z in sorted(groups(cover,lc).items()):
        if name not in lc["vegetation_groups"]:continue
        candidates=np.argwhere(eligible&z)
        for idx in rng.permutation(len(candidates)):
            r,c=map(int,candidates[idx]);b=int(blocks[r,c])
            if b in used:continue
            used.add(b)
            corners=[tr.transform(*(a*(x,y))) for x,y in [(c,r),(c+1,r),(c+1,r+1),(c,r+1)]]
            lon,lat=tr.transform(*(a*(c+.5,r+.5)))
            samples.append({"id":f"H{len(samples)+1:03}","cover":name,"row":r,"col":c,"latitude":lat,"longitude":lon,"footprint":corners,"status":"catalogue pending","noaa_view":f"https://storms.ngs.noaa.gov/storms/harvey/index.html#18/{lat:.6f}/{lon:.6f}"})
            if sum(s["cover"]==name for s in samples)>=8 or len(samples)>=48:break
        if len(samples)>=48:break
    if not samples:raise ValueError("No eligible pilot centers")
    allxy=np.array([p for s in samples for p in s["footprint"]]);bbox=[*allxy.min(axis=0),*allxy.max(axis=0)]
    errors=[];sources=[]
    try:
        items,sources=search_naip(bbox,"2015-01-01","2019-12-31");pair_candidates(samples,items)
    except (OSError,ValueError,KeyError) as exc:errors.append(str(exc)[:300])
    scope="Fixed seeded pilot up to 48 centers, eight per pre-event vegetation group, at most one per 2.4 km block, dry matched 2016–18 Landsat eligibility, no spectral outcome values or CDR displayed. Not representative watershed-wide. NAIP metadata footprint and acquisition dates only; season match <=60 days, no cloud or visual verification. NOAA Harvey mosaic link is a source to inspect, not confirmed local coverage. No imagery redistributed or labels inferred. Review visible canopy loss/discoloration, land conversion and uncertainty independently; missing/unassessable is not no damage."
    json_write(out/"imagery.json",{"scope":scope,"samples":samples,"errors":errors,"source_sha256":{"land_cover":checksum,"landsat":src,"catalogue":sources}})
    write_csv(out/"blind-review.csv",[{"id":s["id"],"cover":s["cover"],"latitude":s["latitude"],"longitude":s["longitude"],"before_date":s.get("before",{}).get("date"),"after_date":s.get("after",{}).get("date"),"before_metadata":s.get("before",{}).get("item_url"),"after_metadata":s.get("after",{}).get("item_url"),"noaa_view":s["noaa_view"],"coverage_status":s["status"],"visible_change":"","confidence":"","reviewer":"","notes":""} for s in samples],["id","cover","latitude","longitude","before_date","after_date","before_metadata","after_metadata","noaa_view","coverage_status","visible_change","confidence","reviewer","notes"])
    print("Imagery roster",len(samples),"metadata pairs",sum("before" in s for s in samples),flush=True)

def amazon(out):
    base="https://raw.githubusercontent.com/geologyin5/deep-canopy-observatory/"+AMAZON_REF+"/"
    index,h=fetch(base+"data/landsat/index.json");region,rh=fetch(base+"data/cdr/region/summary.json")
    checkpoint,ch=fetch(base+"data/cdr/region/checkpoint.json")
    if checkpoint["method_id"]!=region["method_id"]:raise ValueError("Amazon checkpoint method mismatch")
    records=[]
    for tid,t in sorted(checkpoint["tiles"].items()):
        annual=t["metrics"]["annual"]
        def value(y):
            d=annual.get(str(y),{});n=d.get("count",0)
            return (d["sum_C"]/n,d["sum_R"]/n,n) if n>0 else None
        for y,kind in AMAZON_EVENTS.items():
            v=[value(k) for k in (y-1,y,y+1)]
            if any(x is None for x in v):continue
            pre,cur,post=v
            records.append({"tile":tid,"year":y,"type":kind,"pre_n":pre[2],"event_n":cur[2],"following_n":post[2],"event_mean_R":cur[1],"pre_mean_C":pre[0],"event_mean_C":cur[0],"following_mean_C":post[0],"event_minus_pre":cur[0]-pre[0],"following_minus_pre":post[0]-pre[0]})
    scope="Read-only pinned Amazon reconstruction checkpoint. Annual tile aggregates, not pixel-paired or seasonal observations; differing valid eligible pixel counts and incomplete spatial coverage prevent exact BayouWatch replication. Event labels are basin/regional context not local exposure. 2015–16 represented by 2016 annual level; neighboring event years may overlap. No predictive validation, independent biological labels or cross-site numerical equivalence."
    json_write(out/"amazon.json",{"scope":scope,"source_commit":AMAZON_REF,"event_sources":AMAZON_SOURCES,"tiles_done":region["tiles_done"],"tiles_total":region["tiles_total"],"annual_archive_years":[x["year"] for x in index["years"]],"source_sha256":{"index":h,"region":rh,"checkpoint":ch},"records":records})
    keys=["tile","year","type","pre_n","event_n","following_n","event_mean_R","pre_mean_C","event_mean_C","following_mean_C","event_minus_pre","following_minus_pre"]
    write_csv(out/"amazon.csv",records,keys)
    print("Amazon annual tile pilot:",len(records),flush=True)
def page(out):
    parts={}
    for k in ("hazard","imagery","amazon"):
        p=out/(k+".json");parts[k]=json.loads(p.read_text()) if p.exists() else None
    def esc(v):return html.escape(str(v))
    def table(rows,keys):
        if not rows:return "<p>No available records.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+esc(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+esc(r.get(k,"—"))+'</td>' for k in keys)+'</tr>' for r in rows)+'</tbody></table></div>'
    section=[]
    h=parts["hazard"]
    if h:section.append("<h2>Disturbance-specific memory</h2><p>"+esc(h["scope"])+"</p>"+table(h["plans"],["event","type","earlier","status","centers"])+table(h["models"],["event","half_life","axis","model","status","n","rmse","rmse_change_vs_pooled"])+'<p><a href="hazard.csv">Download model comparisons</a></p>')
    else:section.append("<h2>Disturbance-specific memory</h2><p>Awaiting results.</p>")
    i=parts["imagery"]
    if i:
        links=[]
        for s in i["samples"]:
            link=lambda k:'<a href="'+esc(s[k]["item_url"])+'">'+esc(s[k]["date"])+' metadata</a>' if k in s else "—"
            links.append('<tr><td>'+esc(s["id"])+'</td><td>'+esc(s["cover"])+'</td><td>'+esc(s["status"])+'</td><td>'+link("before")+'</td><td>'+link("after")+'</td><td><a href="'+esc(s["noaa_view"])+'">NOAA viewer</a></td></tr>')
        section.append("<h2>Independent Harvey aerial imagery pilot</h2><p>"+esc(i["scope"])+"</p><p>"+esc(i["errors"])+'</p><div class="table-scroll"><table><thead><tr><th>ID</th><th>Pre-event cover</th><th>Availability</th><th>Before</th><th>After</th><th>Emergency imagery</th></tr></thead><tbody>'+''.join(links)+'</tbody></table></div><p><a href="blind-review.csv">Download blank review labels and source links</a>. Record visible change (none/minor/moderate/severe/conversion/unassessable), confidence, reviewer and notes.</p>')
    else:section.append("<h2>Independent imagery</h2><p>Awaiting collection.</p>")
    a=parts["amazon"]
    if a:section.append("<h2>Amazon replication readiness and annual tile pilot</h2><p>"+esc(a["scope"])+"</p><p>"+esc(a["tiles_done"])+" / "+esc(a["tiles_total"])+" tiles reconstructed. Regional annual Landsat years: "+esc(a["annual_archive_years"])+'.</p><p><a href="amazon.csv">Download annual tile trajectories</a> · <a href="amazon.json">Methods and source checksums</a></p>')
    else:section.append("<h2>Amazon replication</h2><p>Awaiting verified archive.</p>")
    (out/"index.html").write_text('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Independent and cross-site evidence | BayouWatch</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../comparative.html">Comparative research</a><h1>Disturbance-specific and independent evidence</h1>'+''.join(section)+'</main></body></html>',encoding="utf-8")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["hazard","imagery","amazon","page"]);arg=p.parse_args()
    out=ROOT/"data/comparative-extension/clear-creek";out.mkdir(parents=True,exist_ok=True)
    if arg.mode=="hazard":hazard(ROOT,out)
    elif arg.mode=="imagery":imagery(ROOT,out)
    elif arg.mode=="amazon":amazon(out)
    else:page(out)
