"""Strict event/space transfer, memory-decay sensitivity and resistance/recovery diagnostics."""
import csv,html,json
import numpy as np
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.harvey_terrain import geo_context,spectral,history_stats
from scripts.harvey_spatial import block_ids,paired_block_estimates
from scripts.harvey_model import design_ridge,splits,metrics
from scripts.event_validation import groups_of_events,history_periods
from scripts.ecological_memory import prior_events,REF
from scripts.multi_event import periods
from scripts.reference_study import read_samples,reference_config,season_references,target_resistance
from scripts.landscape_research import groups
from scripts.land_cover_service import read_snapshot

DECAYS={"unweighted":None,"2-year":2,"5-year":5,"10-year":10}
SCOPE=("Archive-only exploratory event and geographic transfer. All models predict target event-minus-pre spectral score, not CDR or ecological recovery. "
       "Q3 only for transfer; freeze is the sole Q1 event. Event groups are connected components of overlapping pre/event/following quarters. "
       "Chronological training groups must end strictly before the first held pre quarter; retrospective training may include later groups. "
       "All held triplet quarters are censored from the generic history and catalogued prior-event predictors of both training and held observations; "
       "the target's own pre quarter is used only as the explicitly measured precondition and outcome endpoint. "
       "Only complete same-season strictly earlier triples with no censored period enter the prior-event features. "
       "No eligible prior triple means an event cannot enter the matched memory comparison, not zero burden. "
       "All planned eligible training events must be available and at least two non-overlapping training groups must remain. "
       "Baseline uses precondition, terrain, stream distance, historical mean/SD, count of available prior events and age of most recent prior event. "
       "Four fixed alternatives add age-weighted sums of positive decline, persistent deficit and count of declines >=0.05; weight is 2^(-age/half-life), age in calendar years between events. "
       "Every alternative and baseline uses identical complete-case centers; fixed ridge penalty, training-only scaling, five buffered spatial strips, no tuning or selection of best half-life. "
       "No future target outcomes in chronological training, but archive processing and chosen events are retrospective, not a prospective operational forecast. "
       "Spatial rows are not independent event replicates; small and heterogeneous event set; no causal or generalization claim beyond these tests.")
RECOVERY_SCOPE=("One-year same-quarter spectral response, not ecological recovery rate or time to recovery. "
                "All six events, separate Q1/Q3, 1990–1994 reference CDR at event year, pre/event/following dry matched centers. "
                "Bins describe event CDR, not ecological thresholds. Report following-year raw score relative to pre-event score as the primary endpoint, "
                "plus following-year increase relative to the event, which is mechanically coupled to event condition. "
                "Fraction regained is calculated only for observed initial score losses >=0.05, not clipped; >1 is overshoot and <0 further decline. "
                "All-center and pre-event vegetation groups are descriptive; land cover from separate unharmonized snapshots. "
                "CDR saturation and conditioning on initial decline bias interpretation; no causal recovery assertion. "
                "2.4 km occupied-block bootstrap, 1000 replicates, exploratory 95% intervals with small-support suppression, no multiple-test adjustment.")

def decay_weight(age,half):
    if age<=0:raise ValueError("Nonpositive prior event age")
    if half is not None and half<=0:raise ValueError("Invalid half-life")
    return 1. if half is None else 2.**(-age/half)

def eligible_priors(target,events,censor):
    return [e for e in prior_events(target,events) if not set(periods(e))&set(censor)]

def training_groups(groups_,held,mode):
    ids={e["id"] for e in held}; start=min(periods(e)[0] for e in held)
    return [g for g in groups_ if not any(e["id"] in ids for e in g) and
            (mode=="retrospective" or max(periods(e)[2] for e in g)<start)]

def memory_arrays(triples,ages,half):
    if not triples or len(triples)!=len(ages):raise ValueError("Incomplete prior event list")
    a=np.stack(triples)
    ok=np.isfinite(a).all(axis=(0,1))
    w=np.array([decay_weight(age,half) for age in ages]).reshape((-1,)+(1,)*(a.ndim-2))
    decline=a[:,0]-a[:,1]; deficit=a[:,0]-a[:,2]
    return [np.where(ok,(w*v).sum(axis=0),np.nan) for v in (np.maximum(decline,0),np.maximum(deficit,0),(decline>=.05).astype(float))]

def transfer(train,test,shape,axis,buffer):
    base=list(range(9));models={"training mean":[],"baseline":base}
    for i,k in enumerate(DECAYS):models[k]=base+list(range(9+3*i,12+3*i))
    n=sum(len(d["y"]) for d in train);data=train+test
    if not n or not sum(len(d["y"]) for d in test):return []
    x=np.concatenate([d["x"] for d in data]);y=np.concatenate([d["y"] for d in data])
    coord=np.concatenate([d["c"] if axis=="east-west" else d["r"] for d in data])
    span=shape[1] if axis=="east-west" else shape[0];trainable=np.arange(len(y))<n
    ref=np.full(len(y),np.nan);pred={m:np.full(len(y),np.nan) for m in models}
    for _,st,se in splits(coord,span,buffer):
        tr=trainable&st;te=~trainable&se
        if tr.sum()<100 or te.sum()<30:continue
        ref[te]=y[tr].mean()
        for k,cols in models.items():pred[k][te]=design_ridge(x[:,cols],y,tr,te)
    out=[];offset=n
    for d in test:
        sl=slice(offset,offset+len(d["y"]));offset+=len(d["y"]);ok=np.isfinite(ref[sl])
        if not len(ok) or not ok.all():
            out.append({"event":d["id"],"model":"all","status":"incomplete_folds","n":int(ok.sum()),"rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_baseline":None});continue
        stats={k:metrics(y[sl],p[sl],ref[sl]) for k,p in pred.items()}
        for k,m in stats.items():out.append({"event":d["id"],"model":k,"status":"evaluated","n":len(ok),**m,"rmse_change_vs_baseline":m["rmse"]-stats["baseline"]["rmse"]})
    return out

def recovery_fields(pre,event,following):
    loss=pre-event;ok=np.isfinite(pre)&np.isfinite(event)&np.isfinite(following);eligible=ok&(loss>=.05)
    frac=np.full(loss.shape,np.nan);np.divide(following-event,loss,out=frac,where=eligible)
    return {"initial loss":loss,"following minus pre":following-pre,"following minus event":following-event,
            "at or above pre fraction":np.where(ok,(following>=pre).astype(float),np.nan)},frac,eligible

def cdr_bins(r):
    return {"0–<0.80":(r>=0)&(r<.8),"0.80–<0.95":(r>=.8)&(r<.95),"0.95–<1":(r>=.95)&(r<1),"1 (saturated)":r==1}

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root);events=cfg["events"];weights=sm["config"]["weights"]
    out=root/"data/memory-transfer"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True)
    tm=json.loads((hp/"terrain-source.json").read_text())
    if tm["grid"]!=g or tm["flowlines_sha256"]!=sm["flowlines_sha256"] or digest(hp/"terrain.npz")!=tm["archive_sha256"]:raise ValueError("Terrain provenance mismatch")
    with np.load(hp/"terrain.npz",allow_pickle=False) as f:t={k:f[k] for k in f.files}
    sources={"terrain":tm["archive_sha256"],"landsat":{},"reference":{},"cover":{}};cache={}
    def raw(p):
        e=sm["periods"].get(p,{})
        if e.get("status")!="sampled":return None
        sources["landsat"][p]=e["sha256"]
        return read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"])
    def score(p):
        if p not in cache:
            d=raw(p);cache[p]=None if d is None else spectral(d,weights)
        return cache[p]
    q3=[e for e in events if e["quarter"].endswith("Q3")];eventgroups=groups_of_events(q3)
    plans=[];models=[]
    def make(e,prior,censor):
        eid=e["id"];p=periods(e);y=int(e["quarter"][:4]);q=int(e["quarter"][-1])
        pre,cur=score(p[0]),score(p[1])
        triples=[[score(k) for k in periods(z)] for z in prior]
        if pre is None or cur is None or any(v is None for z in triples for v in z):return None
        ages=[y-int(z["quarter"][:4]) for z in prior]
        hist={k:v for k in history_periods(y,q,censor) if (v:=score(k)) is not None}
        _,hm,sd,_=history_stats(hist,mask.shape)
        f=[pre,t["elevation_m"],t["slope_deg"],t["relative_stream_elevation_m"],np.log1p(t["stream_distance_m"]),hm,sd,
           np.full(mask.shape,len(ages),dtype=float),np.full(mask.shape,min(ages),dtype=float)]
        for half in DECAYS.values():f.extend(memory_arrays(triples,ages,half))
        valid=mask&np.isfinite(cur)&np.logical_and.reduce([np.isfinite(v) for v in f]);r,c=np.nonzero(valid)
        if not len(r):return None
        return {"id":eid,"x":np.stack([v[valid] for v in f],axis=1).astype(float),"y":(cur-pre)[valid],"r":r,"c":c,"history":list(hist)}
    for mode in ("chronological","retrospective"):
        for held in eventgroups:
            censor={p for e in held for p in periods(e)};name="+".join(sorted(e["id"] for e in held))
            train_groups=training_groups(eventgroups,held,mode)
            priors={e["id"]:eligible_priors(e,q3,censor) for e in q3}
            eligible_groups=[[e for e in group if priors[e["id"]]] for group in train_groups]
            eligible_groups=[group for group in eligible_groups if group]
            train=[e for group in eligible_groups for e in group]
            rec={"mode":mode,"held_group":name,"held":[e["id"] for e in held],"censored":sorted(censor),
                 "training_groups":[[e["id"] for e in group] for group in eligible_groups],
                 "excluded_no_history":[e["id"] for group in train_groups for e in group if not priors[e["id"]]],
                 "prior_events":{k:[e["id"] for e in v] for k,v in priors.items()},"status":"pending"}
            plans.append(rec)
            if not all(priors[e["id"]] for e in held):rec["status"]="held event has no uncensored earlier triple";continue
            if len(eligible_groups)<2:rec["status"]="fewer than two eligible independent training groups";continue
            tr=[make(e,priors[e["id"]],censor) for e in train];te=[make(e,priors[e["id"]],censor) for e in held]
            if any(d is None for d in tr+te):rec["status"]="missing archive or complete support";continue
            rec["status"]="ready";rec["training_centers"]={d["id"]:len(d["y"]) for d in tr};rec["held_centers"]={d["id"]:len(d["y"]) for d in te}
            rec["history_periods"]={d["id"]:d["history"] for d in tr+te}
            for axis,buffer in [("east-west",10),("north-south",20)]:
                for row in transfer(tr,te,mask.shape,axis,buffer):models.append({"mode":mode,"held_group":name,"axis":axis,"buffer_m":buffer*120,**row})
    # Resistance versus following-year condition, harmonized fixed reference.
    rc=reference_config(root);refs={};recovery=[];recovery_plan=[];blocks=block_ids(mask.shape,20)
    lc=cfg["land_cover"];cp=root/"data/land-cover-service"/cfg["watershed"];cm=json.loads((cp/"manifest.json").read_text())
    if cm["grid"]!=g:raise ValueError("Cover grid mismatch")
    for e in events:
        eid=e["id"];p=periods(e);q=int(p[0][-1]);year=int(p[0][:4]);ready={"event":eid,"status":"missing archive","cover_year":year};recovery_plan.append(ready)
        if q not in refs:
            r,_,h=season_references(sp,sm,rc,q);refs[q]=r.get(REF);sources["reference"].update(h)
        if refs[q] is None:ready["status"]="reference pending";continue
        arr=[score(k) for k in p]
        if any(v is None for v in arr):continue
        pre,cur,post=arr;event_cdr=target_resistance(raw(p[1]),{REF:refs[q]},rc,weights)[0][REF]
        fields,fraction,declined=recovery_fields(*arr);fields={"event CDR":event_cdr,**fields}
        valid=mask&np.logical_and.reduce([np.isfinite(v) for v in fields.values()])
        ready["status"]="ready" if valid.any() else "no eligible centers";ready["matched_centers"]=int(valid.sum());ready["initial_decline_centers"]=int((valid&declined).sum())
        zones={"all centers":mask};v=None
        if year==2016:
            cp16=hp/"land2016.npz";m=json.loads((hp/"land2016.json").read_text())
            if m["grid"]!=g or digest(cp16)!=m["archive_sha256"]:raise ValueError("2016 cover provenance")
            with np.load(cp16,allow_pickle=False) as f:v=f["land_cover"]
            if v.shape!=mask.shape:raise ValueError("Cover shape")
            sources["cover"][str(year)]={"source":"2016 diagnostic","sha256":m["archive_sha256"]}
        elif str(year) in cm["years"]:
            m=cm["years"][str(year)];v=read_snapshot(cp,m,mask,g,lc["classes"])
            sources["cover"][str(year)]={"source":m["version"],"sha256":m["archive_sha256"]}
        ready["cover_available"]=v is not None
        if v is not None:zones.update({k:z&mask for k,z in groups(v,lc).items() if k in lc["vegetation_groups"]})
        for zone,z in zones.items():
            for label,b in cdr_bins(event_cdr).items():
                for cohort,m,metrics_ in [("all matched",valid&z&b,fields),("initial loss >=0.05",valid&z&b&declined,{**fields,"fraction regained":fraction})]:
                    est=paired_block_estimates(m,blocks,list(metrics_.values()),f"{eid}/{zone}/{label}/{cohort}",20)
                    for k,stats in zip(metrics_,est["estimates"]):
                        recovery.append({"event":eid,"group":zone,"cdr_bin":label,"cohort":cohort,"metric":k,"n":est["n"],"blocks":est["blocks"],"status":est["status"],**stats})
    report={"scope":SCOPE,"recovery_scope":RECOVERY_SCOPE,"reference":REF,"decays":DECAYS,"fold_plan":plans,"models":models,
            "recovery_readiness":recovery_plan,"recovery":recovery,"source_sha256":sources}
    json_write(out/"report.json",report)
    primary=[r for r in recovery if r["group"]=="all centers" and r["metric"] in ("following minus pre","fraction regained","at or above pre fraction")]
    json_write(out/"summary.json",{"scope":SCOPE,"recovery_scope":RECOVERY_SCOPE,"fold_plan":plans,"models":models,"recovery_readiness":recovery_plan,"recovery":primary})
    for name,rows,fields in [("transfer.csv",models,["mode","held_group","axis","buffer_m","event","model","status","n","rmse","mae","skill_vs_training_mean","rmse_change_vs_baseline"]),("recovery.csv",recovery,["event","group","cdr_bin","cohort","metric","n","blocks","status","mean","lower","upper"])]:
        with (out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    def cell(v):return "—" if v is None else html.escape(f"{v:.5f}" if isinstance(v,float) else str(v))
    def table(rs,keys):
        if not rs:return "<p>No eligible observations; see fold readiness.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+cell(r.get(k))+'</td>' for k in keys)+'</tr>' for r in rs)+'</tbody></table></div>'
    (out/"index.html").write_text(f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Memory transfer and recovery | BayouWatch</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../comparative.html">Comparative research</a><h1>Ecological memory transfer and recovery sensitivity</h1><p>{html.escape(SCOPE)}</p><h2>Fold readiness</h2>{table(plans,["mode","held_group","training_groups","excluded_no_history","status","held_centers"])}<h2>Chronological and unseen-event memory decay tests</h2><p>Negative RMSE change versus baseline indicates improvement. All four candidate memory functions are retained; no fitted half-life.</p>{table(models,["mode","event","axis","model","status","n","rmse","skill_vs_training_mean","rmse_change_vs_baseline"])}<h2>Resistance versus following-year condition</h2><p>{html.escape(RECOVERY_SCOPE)}</p>{table(recovery_plan,["event","status","matched_centers","initial_decline_centers","cover_available"])}{table(primary,["event","cdr_bin","cohort","metric","n","mean","lower","upper"])}<p><a href="transfer.csv">All transfer comparisons (CSV)</a> · <a href="recovery.csv">All vegetation classes and response metrics (CSV)</a> · <a href="report.json">Full methods, readiness and provenance (JSON)</a></p></main></body></html>""",encoding="utf-8")
    print("Transfer",len(models),"rows;",len(recovery),"resistance-recovery rows;",sum(r["status"]=="ready" for r in plans),"ready event-group plans",flush=True)
    return report

if __name__=="__main__":build()
