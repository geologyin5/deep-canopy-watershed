"""Six-event comparison on a fixed Clear Creek grid; never infer local exposure from a regional event."""
import argparse, csv, html, json
from pathlib import Path
import numpy as np
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.landscape_research import groups,event_compare
from scripts.land_cover_service import read_snapshot
from scripts.reference_study import reference_config,read_samples,season_references,target_resistance
from scripts.harvey_terrain import geo_context,spectral,history_stats
from scripts.harvey_spatial import paired_block_estimates,block_ids
from scripts.harvey_model import evaluate

SCOPE=("Matched same-calendar-quarter annual comparisons on valid dry 120 m sample centers. "
       "Pre/event/following quarters may include multiple disturbances; 2023 drought and 2024 Beryl share comparison years. "
       "Quarterly medians may combine scenes before and after the event, especially Beryl and the February freeze. "
       "Q1 freeze is not directly interchangeable with Q3 summer conditions. Regional event labels do not establish local exposure, "
       "and later spectral increases are not verified ecological recovery. The Harvey flood polygon is NOT transferred to other events. "
       "2016 original diagnostic land cover and release-unpinned USGS service snapshots are reported as pre-event context only; no class transitions or cross-release class stability claims. "
       "CDR is a clipped spectral-reference ratio, not validated ecological resistance; only completely resolved reference windows ending before the pre-event year are admitted. "
       "An early historical reference may be used for pre-2014 events in this separate exploratory analysis; the main CDR archive and eligibility are unchanged.")
MEMORY_SCOPE=("At least five available valid dry same-quarter years from 1990 through two years before the event "
              "(pre-event comparison year excluded). Historical mean and sample SD are predictive features, not causal mechanisms. "
              "Same-support fixed ridge models use geographically held-out strips with 1.2 km buffer and a 2.4 km perpendicular sensitivity. "
              "All events use identical feature definitions: pre-event score, modern terrain, stream distance, and historical mean/SD. "
              "No land cover or flood flag in these comparable models; class-specific descriptive summaries are separate. "
              "Drop-history tests conditional predictive contribution. Pre-event score is part of the event contrast, so coupling is possible. "
              "No independent watershed or temporal event holdout; no model tuning, significance claims, or causal attribution.")
def periods(e):
    y,q=e["quarter"].split("-");y=int(y)
    return [f"{yr}-{q}" for yr in (y-1,y,y+1)]

def plan_events(events,entries,limit=6):
    if not 0<=limit<=6:raise ValueError("Limit 0–6")
    # Complete one event triple at a time, reuse overlapping periods.
    todo=list(dict.fromkeys(p for e in events for p in periods(e) if p not in entries))
    return todo[:limit]

def prior_cover_year(e):return int(e["quarter"][:4])-1

def plan_cover(events,existing,limit=2):
    if not 0<=limit<=2:raise ValueError("Limit 0–2")
    return [y for y in dict.fromkeys(prior_cover_year(e) for e in events) if y!=2016 and 1985<=y<=2023 and str(y) not in existing][:limit]

def allowed_refs(refs,rc,pre_year):
    return {w["id"]:refs[w["id"]] for w in rc["windows"] if w["end"]<pre_year and w["id"] in refs}

def compare_rows(ev,cohort,group,zone,fields,blocks):
    rows=[]
    for name,vs in fields.items():
        m=zone&np.logical_and.reduce([np.isfinite(v) for v in vs])
        deltas=[*vs,vs[1]-vs[0],vs[2]-vs[1],vs[2]-vs[0]]
        label=f"{ev}/{cohort}/{group}/{name}"
        est=paired_block_estimates(m,blocks,deltas,label,20)
        for contrast,val in zip(("pre","event","following","event minus pre","following minus event","following minus pre"),est["estimates"]):
            rows.append({"event":ev,"cohort":cohort,"group":group,"metric":name,"contrast":contrast,"n":est["n"],"blocks":est["blocks"],"status":est["status"],**val})
    return rows

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root)
    lc=cfg["land_cover"];weights=sm["config"]["weights"];entries=sm["periods"]
    out=root/"data/multi-event"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True)
    terrain_meta=json.loads((hp/"terrain-source.json").read_text())
    if terrain_meta["grid"]!=g or terrain_meta["flowlines_sha256"]!=sm["flowlines_sha256"] or digest(hp/"terrain.npz")!=terrain_meta["archive_sha256"]:raise ValueError("Terrain provenance mismatch")
    with np.load(hp/"terrain.npz",allow_pickle=False) as f:t={k:f[k] for k in f.files}
    cp=root/"data/land-cover-service"/cfg["watershed"];cm=json.loads((cp/"manifest.json").read_text()) if (cp/"manifest.json").exists() else {"years":{},"grid":g}
    if cm["grid"]!=g:raise ValueError("Land-cover service grid mismatch")
    sources={};covers={}; cache={}; rc=reference_config(root);refcache={};reference_sources={};blocks=block_ids(mask.shape,20)
    def load(p):
        if p not in cache:
            e=entries.get(p,{})
            if e.get("status")!="sampled":return None
            sources[p]=e["sha256"]
            cache[p]=read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"])
        return cache[p]
    def cover(y):
        if y==2016:
            p=hp/"land2016.npz";m=json.loads((hp/"land2016.json").read_text())
            if m["grid"]!=g or digest(p)!=m["archive_sha256"]:raise ValueError("2016 land cover checksum")
            with np.load(p,allow_pickle=False) as f:v=f["land_cover"]
            if v.shape!=mask.shape:raise ValueError("2016 cover shape")
            covers[str(y)]={"source":"Original 2016 diagnostic snapshot","sha256":m["archive_sha256"]}
            return v
        if str(y) in cm["years"]:
            e=cm["years"][str(y)];v=read_snapshot(cp,e,mask,g,lc["classes"])
            covers[str(y)]={"source":e["version"],"sha256":e["archive_sha256"]}
            return v
        return None
    rows=[];models=[];readiness=[];ready={}
    for e in cfg["events"]:
        eid=e["id"];p=periods(e);y=prior_cover_year(e);q=int(p[0][-1])
        record={**e,"periods":p,"period_status":{k:entries.get(k,{}).get("status","not_collected") for k in p},"pre_cover_year":y,"pre_cover_available":False,"status":"waiting_for_three_sampled_quarters"}
        v=cover(y);record["pre_cover_available"]=v is not None
        ds=[load(k) for k in p];readiness.append(record)
        if any(d is None for d in ds):continue
        ok=event_compare(ds)
        if not ok.any():record["status"]="no_common_dry_centers";continue
        record["status"]="ready";record["paired_centers"]=int(ok.sum())
        scores=[spectral(d,weights) for d in ds]
        fields={"NDVI":[d["ndvi"] for d in ds],"NBR":[d["nbr"] for d in ds],"spectral score":scores}
        if q not in refcache:
            refs,refready,hashes=season_references(sp,sm,rc,q);refcache[q]=(refs,refready);reference_sources.update(hashes)
        refs,refready=refcache[q];refs=allowed_refs(refs,rc,y)
        record["reference_readiness"]={w["id"]:(refready[w["id"]] if w["end"]<y else {"status":"overlaps_event_or_pre_period"}) for w in rc["windows"]}
        for k in refs:fields["CDR "+k]=[target_resistance(d,{k:refs[k]},rc,weights)[0][k] for d in ds]
        zones={"all cover":ok}
        if v is not None:zones.update({k:ok&z for k,z in groups(v,lc).items() if k in lc["vegetation_groups"]})
        for group,zone in zones.items():rows.extend(compare_rows(eid,"event-specific",group,zone,fields,blocks))
        ready[eid]=(ok,fields,q)
        hist={}
        for yr in range(1990,y):
            h=f"{yr}-Q{q}";d=load(h)
            if d is not None:hist[h]=spectral(d,weights)
        n,mean,sd,_=history_stats(hist,mask.shape)
        record["historical_periods"]=list(hist)
        record["historical_eligible_centers"]=int((ok&np.isfinite(sd)).sum())
        # Disturbance compared with earlier mean and within-center historical SD, without interpreting as a z-test.
        for group,zone in zones.items():
            hmetrics={"historical mean":mean,"historical SD":sd,"event minus historical mean":scores[1]-mean}
            for name,value in hmetrics.items():
                m=zone&np.isfinite(value)
                res=paired_block_estimates(m,blocks,[value],f"{eid}/{group}/{name}",20)
                rows.append({"event":eid,"cohort":"history eligible","group":group,"metric":name,"contrast":"level","n":res["n"],"blocks":res["blocks"],"status":res["status"],**res["estimates"][0]})
        cov=[scores[0],t["elevation_m"],t["slope_deg"],t["relative_stream_elevation_m"],np.log1p(t["stream_distance_m"]),mean,sd]
        complete=ok&np.logical_and.reduce([np.isfinite(x) for x in cov])
        record["model_centers"]=int(complete.sum())
        if complete.any():
            x=np.stack([c[complete] for c in cov],axis=1).astype(float)
            fg={"precondition":[0],"terrain":[1,2,3],"proximity":[4],"history":[5,6]}
            for response,yvalue in [("event minus pre",scores[1]-scores[0]),("following minus event",scores[2]-scores[1])]:
                for axis,buffer in [("east-west",10),("north-south",20)]:
                    for r in evaluate(x,yvalue[complete],np.nonzero(complete),fg,"all complete centers",response,mask.shape,axis,buffer):
                        if r["model"]=="2016 condition":r["model"]="pre-event condition"
                        models.append({"event":eid,**r})
    # Only compare numerical values on identical sample locations across the complete prespecified event set.
    cohorts={}
    for name,event_ids in [("all six events",[e["id"] for e in cfg["events"]]),("Q3 events",[e["id"] for e in cfg["events"] if e["quarter"].endswith("Q3")])]:
        if not all(k in ready for k in event_ids):
            cohorts[name]={"status":"waiting_for_all_events","events":event_ids,"missing":[k for k in event_ids if k not in ready]};continue
        common=np.logical_and.reduce([ready[k][0] for k in event_ids])
        common_refs=set.intersection(*(set(ready[k][1]) for k in event_ids))
        for metric in sorted(common_refs):
            zone=common&np.logical_and.reduce([np.isfinite(v) for k in event_ids for v in ready[k][1][metric]])
            for k in event_ids:rows.extend(compare_rows(k,name,"all cover",zone,{metric:ready[k][1][metric]},blocks))
        cohorts[name]={"status":"ready" if common.any() else "no_common_centers","events":event_ids,"paired_centers":int(common.sum()),"common_metrics":sorted(common_refs)}
    report={"scope":SCOPE,"memory_scope":MEMORY_SCOPE,"uncertainty":"1000 occupied-block bootstrap replicates, 2.4 km blocks, exploratory 95% intervals; withheld below 30 samples or 8 blocks, no multiple-comparison correction.","events":readiness,"cohorts":cohorts,"rows":rows,"models":models,
            "source_sha256":{"landsat":sources,"references":reference_sources,"land_cover":covers,"terrain":terrain_meta["archive_sha256"]}}
    json_write(out/"report.json",report)
    keys=("event","cohort","group","metric","contrast","n","blocks","status","mean","lower","upper")
    for name,rs,fields in [("comparison.csv",rows,keys),("models.csv",models,list(models[0]) if models else ["event","status"])]:
        with (out/name).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rs)
    primary=[r for r in rows if r["group"]=="all cover" and r["cohort"]=="event-specific" and r["metric"] in ("spectral score","CDR ref_1990_1994") and r["contrast"] in ("event minus pre","following minus event","event","following")]
    pooled=[r for r in models if r["fold"]=="pooled" and r["model"] in ("mean only","pre-event condition","full","drop history","all")]
    # The reused model helper's baseline name is renamed to apply to all event years.
    for rs in (models,pooled):
        for r in rs:
            if r["model"]=="2016 condition":r["model"]="pre-event condition"
    json_write(out/"summary.json",{"events":readiness,"cohorts":cohorts,"primary":primary,"models":pooled})
    def cell(v):return "—" if v is None else html.escape(f"{v:.5f}" if isinstance(v,float) else str(v))
    def table(rs,keys):
        if not rs:return "<p>Awaiting eligible observations.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+cell(r.get(k))+'</td>' for k in keys)+'</tr>' for r in rs)+'</tbody></table></div>'
    eventrows=[{"event":e["title"],"periods":", ".join(e["periods"]),"status":e["status"],"matched centers":e.get("paired_centers"),"pre-event cover":str(e["pre_cover_year"])+(" available" if e["pre_cover_available"] else " pending"),"historical centers":e.get("historical_eligible_centers")} for e in readiness]
    commonrows=[r for r in rows if r["cohort"] in cohorts and r["metric"]=="spectral score" and r["contrast"] in ("event minus pre","following minus event")]
    linklist=" · ".join('<a href="'+html.escape(e["source"],quote=True)+'">'+html.escape(e["title"])+'</a>' for e in readiness)
    page=f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Multi-disturbance comparison | DeepCanopy</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../landscape.html">Landscape research</a><h1>Multi-disturbance response and ecological memory</h1><p>{html.escape(SCOPE)}</p><p>{html.escape(report['uncertainty'])}</p><p>Regional documentation: {linklist}</p><h2>Event readiness</h2>{table(eventrows,["event","periods","status","matched centers","pre-event cover","historical centers"])}<h2>Event-specific paired contrasts and CDR</h2>{table(primary,["event","metric","contrast","n","mean","lower","upper"])}<h2>Shared-center comparisons</h2><p>{html.escape(str(cohorts))}</p>{table(commonrows,["event","cohort","contrast","n","mean","lower","upper"])}<h2>Ecological memory: spatial holdout diagnostics</h2><p>{html.escape(MEMORY_SCOPE)}</p><p>Positive drop-history ΔRMSE indicates that held-out error increases when historical features are removed.</p>{table(pooled,["event","response","axis","model","status","test_n","rmse","skill_vs_training_mean","rmse_change_vs_full"])}<p><a href="comparison.csv">All vegetation groups, metrics and intervals (CSV)</a> · <a href="models.csv">All held-out predictions summary by fold (CSV)</a> · <a href="report.json">Methods, readiness and provenance (JSON)</a></p></main></body></html>"""
    (out/"index.html").write_text(page,encoding="utf-8")
    print("Multi-event report",sum(e["status"]=="ready" for e in readiness),"of",len(readiness),"events ready",flush=True)
    return report

def main():
    p=argparse.ArgumentParser();p.add_argument("--plan-satellite",action="store_true");p.add_argument("--plan-cover",action="store_true");p.add_argument("--limit",type=int);a=p.parse_args()
    cfg,sat,af,mask,g,sp,hp,sm,net=geo_context(ROOT)
    if a.plan_satellite:print(*plan_events(cfg["events"],sm["periods"],a.limit if a.limit is not None else 6))
    elif a.plan_cover:
        mp=ROOT/"data/land-cover-service"/cfg["watershed"]/"manifest.json"
        years=json.loads(mp.read_text())["years"] if mp.exists() else {}
        print(*plan_cover(cfg["events"],years,a.limit if a.limit is not None else 2))
    else:build()
if __name__=="__main__":main()
