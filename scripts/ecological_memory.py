"""Archive-only ecological memory: strictly earlier event triplets and same-season comparisons."""
import csv,html,json
import numpy as np
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.harvey_terrain import geo_context,spectral,history_stats
from scripts.harvey_spatial import block_ids,paired_block_estimates
from scripts.harvey_model import evaluate
from scripts.landscape_research import groups
from scripts.land_cover_service import read_snapshot
from scripts.reference_study import read_samples,reference_config,season_references,target_resistance
from scripts.multi_event import periods

REF="ref_1990_1994"
SCOPE=("Exploratory retrospective associations, not verified ecological memory mechanisms or causal effects. "
       "Same-quarter 120 m dry Landsat sample centers; pre/event/following are annual quarterly composites, not immediate before/after imagery. "
       "Only strictly earlier same-season named event triples whose following quarter precedes the target pre quarter enter cumulative predictors. "
       "All expected earlier triples must be complete at a center; absence of a record is never zero disturbance. "
       "Burden is the sum of positive spectral declines; persistent deficit sums positive pre-minus-following differences; neither is a physical dose. "
       "Count uses a fixed 0.05 score decline, with 0.10 sensitivity. Counts describe only catalogued events. "
       "Fixed bins and 2.4 km occupied-block bootstrap (1000 draws) are descriptive, no multiple-testing correction. "
       "Pre-event land-cover context is from separate archived snapshots, not harmonized class transitions; 2016 diagnostic snapshot differs from release-unpinned USGS WCS. "
       "CDR uses only the fixed 1990–1994 reference, clipped and potentially saturated; not independently verified ecological resistance. "
       "Following-year score retention is not time-to-recovery or evidence of ecological recovery. "
       "Within-target buffered spatial holdouts compare terrain, precondition and historical mean/SD versus adding prior event burden, deficit and count. "
       "No out-of-event generalization claim, no tuning, no independent ecosystem measurements. "
       "Adjacent 2023/2024 contrasts share an endpoint and are mechanically coupled; shown as trajectory only, never predictive evidence.")

def prior_events(target,events):
    p=periods(target)
    return sorted([e for e in events if periods(e)[0][-2:]==p[0][-2:] and periods(e)[2]<p[0]],key=lambda e:e["quarter"])

def prior_features(triples):
    if not triples:raise ValueError("No eligible earlier events")
    a=np.stack(triples) # event, pre/current/following, grid
    ok=np.isfinite(a).all(axis=(0,1))
    decline=a[:,0]-a[:,1]; residual=a[:,0]-a[:,2]
    vals={"burden":np.maximum(decline,0).sum(axis=0),
          "persistent deficit":np.maximum(residual,0).sum(axis=0),
          "count 0.05":(decline>=.05).sum(axis=0),
          "count 0.10":(decline>=.10).sum(axis=0)}
    return {k:np.where(ok,v,np.nan) for k,v in vals.items()}

def bins(v):
    return {"zero":v==0,">0–<0.05":(v>0)&(v<.05),"0.05–<0.15":(v>=.05)&(v<.15),"≥0.15":v>=.15}

def rows_for(event,cohort,zones,fields,blocks,rows):
    for zone,m in zones.items():
        valid=m&np.logical_and.reduce([np.isfinite(v) for v in fields.values()])
        est=paired_block_estimates(valid,blocks,list(fields.values()),f"{event}/{cohort}/{zone}",20)
        for k,v in zip(fields,est["estimates"]):
            rows.append({"event":event,"cohort":cohort,"group":zone,"metric":k,"n":est["n"],"blocks":est["blocks"],"status":est["status"],**v})

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root)
    events=cfg["events"];weights=sm["config"]["weights"];rc=reference_config(root);lc=cfg["land_cover"]
    out=root/"data/ecological-memory"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True)
    cp=root/"data/land-cover-service"/cfg["watershed"];cm=json.loads((cp/"manifest.json").read_text())
    if cm["grid"]!=g:raise ValueError("Cover grid mismatch")
    tm=json.loads((hp/"terrain-source.json").read_text())
    if tm["grid"]!=g or tm["flowlines_sha256"]!=sm["flowlines_sha256"] or digest(hp/"terrain.npz")!=tm["archive_sha256"]:raise ValueError("Terrain provenance mismatch")
    with np.load(hp/"terrain.npz",allow_pickle=False) as f:t={k:f[k] for k in f.files}
    sources={"landsat":{},"references":{},"land_cover":{},"terrain":tm["archive_sha256"]}
    cache={};refs={};readiness=[];rows=[];models=[];triples={};blocks=block_ids(mask.shape,20)
    def raw(p):
        e=sm["periods"].get(p,{})
        if e.get("status")!="sampled":return None
        sources["landsat"][p]=e["sha256"]
        return read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"])
    def score(p):
        if p not in cache:
            d=raw(p);cache[p]=None if d is None else spectral(d,weights)
        return cache[p]
    def cover(y):
        if y==2016:
            p=hp/"land2016.npz";m=json.loads((hp/"land2016.json").read_text())
            if m["grid"]!=g or digest(p)!=m["archive_sha256"]:raise ValueError("2016 cover checksum")
            with np.load(p,allow_pickle=False) as f:v=f["land_cover"]
            if v.shape!=mask.shape:raise ValueError("Cover shape")
            sources["land_cover"][str(y)]={"source":"Original 2016 diagnostic","sha256":m["archive_sha256"]}
            return v
        e=cm["years"].get(str(y))
        if e is None:return None
        v=read_snapshot(cp,e,mask,g,lc["classes"]);sources["land_cover"][str(y)]={"source":e["version"],"sha256":e["archive_sha256"]}
        return v
    for e in events:
        p=periods(e);v=[score(k) for k in p]
        if all(x is not None for x in v):triples[e["id"]]=v
    for e in sorted(events,key=lambda z:z["quarter"]):
        eid=e["id"];p=periods(e);year=int(p[0][:4]);q=int(p[0][-1])
        earlier=prior_events(e,events);ids=[x["id"] for x in earlier]
        rec={"event":eid,"periods":p,"earlier_events":ids,"cover_year":year,"cover_available":False,"status":"missing_target","memory_status":"not evaluated"}
        readiness.append(rec)
        if eid not in triples:continue
        pre,cur,post=triples[eid];delta=cur-pre;change=post-cur;residual=post-pre
        v=cover(year);rec["cover_available"]=v is not None
        zones={"all centers":mask}
        if v is not None:zones.update({k:z&mask for k,z in groups(v,lc).items() if k in lc["vegetation_groups"]})
        rec["status"]="ready";rec["target_triplet_n"]=int((mask&np.isfinite(pre)&np.isfinite(cur)&np.isfinite(post)).sum())
        rows_for(eid,"event and one-year spectral response",zones,{"pre":pre,"event":cur,"following":post,"event minus pre":delta,"following minus event":change,"following minus pre":residual,
            "following at or above pre fraction":np.where(np.isfinite(residual),(residual>=0).astype(float),np.nan)},blocks,rows)
        if q not in refs:
            r,_,h=season_references(sp,sm,rc,q);refs[q]=r.get(REF);sources["references"].update(h)
        if refs[q] is not None:
            rr=[target_resistance(raw(k),{REF:refs[q]},rc,weights)[0][REF] for k in p]
            rows_for(eid,"fixed historical CDR response",zones,{"pre":rr[0],"event":rr[1],"following":rr[2],"event minus pre":rr[1]-rr[0],"following minus pre":rr[2]-rr[0]},blocks,rows)
            rec["cdr_status"]="ready"
        else:rec["cdr_status"]="reference pending"
        if not ids:rec["memory_status"]="no strictly earlier same-season event";continue
        if not all(k in triples for k in ids):rec["memory_status"]="earlier triplet missing";continue
        f=prior_features([triples[k] for k in ids]);burden=f["burden"]
        pair_ok=np.isfinite(pre)&np.isfinite(cur)&np.isfinite(burden)&mask
        rec["memory_status"]="ready" if pair_ok.any() else "no common support";rec["memory_pair_n"]=int(pair_ok.sum())
        fields={**f,"target event minus pre":delta}
        for zone,m in zones.items():
            zz={zone+" / "+k:m&pair_ok&z for k,z in bins(burden).items()}
            rows_for(eid,"prior burden bins (target pair)",zz,fields,blocks,rows)
            rows_for(eid,"prior burden bins (target triplet)",zz,{**fields,"target following minus pre":residual},blocks,rows)
        hist={}
        for yr in range(1990,year):
            k=f"{yr}-Q{q}";s=score(k)
            if s is not None:hist[k]=s
        _,mean,sd,_=history_stats(hist,mask.shape)
        base=[pre,t["elevation_m"],t["slope_deg"],t["relative_stream_elevation_m"],np.log1p(t["stream_distance_m"]),mean,sd]
        for threshold in ("0.05","0.10"):
            cov=base+[f["burden"],f["persistent deficit"],f["count "+threshold]]
            valid=pair_ok&np.logical_and.reduce([np.isfinite(x) for x in cov])
            if not valid.any():continue
            x=np.stack([z[valid] for z in cov],axis=1).astype(float)
            fg={"precondition":[0],"terrain":[1,2,3,4],"history":[5,6],"prior events":[7,8,9]}
            for axis,buffer in [("east-west",10),("north-south",20)]:
                for row in evaluate(x,delta[valid],np.nonzero(valid),fg,"all complete centers","target event minus pre",mask.shape,axis,buffer):
                    models.append({"event":eid,"decline_threshold":threshold,**row})
    # Adjacent event-year transitions share 2023; report only the three-level trajectory.
    for first,second in zip(sorted(events,key=lambda z:z["quarter"]),sorted(events,key=lambda z:z["quarter"])[1:]):
        p=periods(first);n=periods(second)
        if p[1:]!=n[:2] or first["id"] not in triples or second["id"] not in triples:continue
        pre,cur,post=triples[first["id"]];v=cover(int(p[0][:4]))
        zones={"all centers":mask}
        if v is not None:zones.update({k:z&mask for k,z in groups(v,lc).items() if k in lc["vegetation_groups"]})
        rows_for(first["id"]+" + "+second["id"],"adjacent shared endpoint; descriptive only",zones,
                 {p[0]:pre,p[1]:cur,p[2]:post,"first contrast":cur-pre,"second contrast":post-cur,"net":post-pre},blocks,rows)
    report={"scope":SCOPE,"reference":REF,"readiness":readiness,"rows":rows,"models":models,"source_sha256":sources}
    json_write(out/"report.json",report)
    pooled=[r for r in models if r["fold"]=="pooled" and r["model"] in ("full","drop prior events","mean only","all")]
    json_write(out/"summary.json",{"scope":SCOPE,"readiness":readiness,"primary_models":pooled,"primary_rows":[r for r in rows if r["group"].startswith("all centers")],"reference":REF})
    for name,data,fields in [("comparisons.csv",rows,["event","cohort","group","metric","n","blocks","status","mean","lower","upper"]),("models.csv",models,list(models[0]) if models else ["event","status"])]:
        with (out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(data)
    def cell(v):return "—" if v is None else html.escape(f"{v:.5f}" if isinstance(v,float) else str(v))
    def table(rs,keys):
        if not rs:return "<p>No eligible observations.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+cell(r.get(k))+'</td>' for k in keys)+'</tr>' for r in rs)+'</tbody></table></div>'
    primary=[r for r in rows if r["cohort"]=="prior burden bins (target pair)" and r["metric"]=="target event minus pre"]
    response=[r for r in rows if r["cohort"] in ("event and one-year spectral response","fixed historical CDR response") and r["metric"] in ("event minus pre","following minus pre")]
    (out/"index.html").write_text(f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Ecological memory | BayouWatch</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../comparative.html">Comparative research</a><h1>Cumulative disturbance and ecological memory</h1><p>{html.escape(SCOPE)}</p><h2>Event and history readiness</h2>{table(readiness,["event","earlier_events","cover_year","cover_available","target_triplet_n","memory_status","memory_pair_n","cdr_status"])}<h2>Prior-event burden and later vegetation response</h2>{table(primary,["event","group","n","mean","lower","upper"])}<h2>Spatial holdout: incremental value of prior events</h2><p>Positive drop-prior-events ΔRMSE indicates that removing prior-event features increases error; negative values indicate deterioration when they are added.</p>{table(pooled,["event","decline_threshold","axis","model","status","test_n","rmse","rmse_change_vs_full"])}<h2>Land-cover-specific event and following-year response</h2>{table(response,["event","cohort","group","metric","n","mean","lower","upper"])}<p><a href="comparisons.csv">All comparisons and adjacent trajectories (CSV)</a> · <a href="models.csv">All spatial folds (CSV)</a> · <a href="report.json">Methods and checksums (JSON)</a></p></main></body></html>""",encoding="utf-8")
    print("Ecological memory",len(rows),"comparison rows",len(models),"model rows",flush=True)
    return report

if __name__=="__main__":build()
