"""Retrospective event-and-space transfer and predeclared placebo-year diagnostics.

No additional raster downloads; no verified absence of disturbances is inferred.
"""
import csv, html, json
import numpy as np
from scripts.collect_watershed import ROOT,json_write
from scripts.collect_satellite import digest
from scripts.reference_study import read_samples
from scripts.harvey_terrain import geo_context,spectral,history_stats
from scripts.harvey_model import design_ridge,splits,metrics
from scripts.harvey_spatial import paired_block_estimates,block_ids
from scripts.multi_event import periods

TRANSFER_SCOPE=("Retrospective leave-disturbance-group-out AND leave-geographic-strip-out validation, not a prospective forecast. "
                "Events sharing any pre/event/following quarter are grouped transitively; the held group is wholly excluded from training, "
                "and all its triplet quarters are censored from every event's historical features. Only pre/event pairs determine outcome support; no following-year eligibility. "
                "Primary transfer is among Q3 events only. The Q1 freeze is withheld from that analysis; an explicitly labeled cross-season sensitivity tests freeze against Q3 training. "
                "Five geographic strips with 1.2 km buffer; perpendicular 2.4 km sensitivity. Training-only ridge scaling and fixed 0.01 penalty, no tuning. "
                "Later events can enter training for earlier held events, so this is retrospective rather than chronological prediction. "
                "Feature definitions are pre-event score, modern elevation/slope/relative stream elevation (not HAND), log distance to streams, "
                "historical same-quarter mean and SD from 1990 through two years before each event, minimum five valid dry years. "
                "No event identity, mapped flood extent, following-year data or local event intensity as predictor. Historical association is not causal; "
                "pre-event score is mathematically coupled to the target. Pooled results require every occupied spatial fold to pass; scores are paired on identical test rows.")
PLACEBO_SCOPE=("Calendar-predeclared comparison transitions: 1990–1995 Q1/Q3, 2013–2015 Q3 and 2019–2021 Q3. "
               "Any quarter used in the six event triplets is excluded from candidates. Period selection does not depend on vegetation response. "
               "These are uncatalogued-year placebo candidates, NOT independently verified non-disturbance controls; other weather, disturbance, land-use and sensor changes may occur. "
               "Within each season all available event and placebo transitions are compared on the exact same valid dry sample centers. "
               "The Q1 and Q3 cohorts are separate; overlapping event windows and consecutive placebo transitions are correlated, not independent replicates. "
               "Fixed absolute and decline thresholds 0.05 and 0.10 spectral-score units are diagnostic, not calibrated detection cutoffs. "
               "No p-value or causal attribution. Exploratory 2.4 km spatial-block percentile intervals are withheld with fewer than 30 centers or eight occupied blocks.")
MODELS={"training mean":[],"pre-event only":[0],"full":[0,1,2,3,4,5,6],"drop history":[0,1,2,3,4]}
WINDOWS=((1990,1995,1),(1990,1995,3),(2013,2015,3),(2019,2021,3))

def groups_of_events(events):
    """Connected components of triplet-period overlap."""
    groups=[]
    for e in events:
        current=[e];seen=set(periods(e))
        remaining=[]
        for g in groups:
            if seen.intersection(p for x in g for p in periods(x)):
                current+=g;seen.update(p for x in g for p in periods(x))
            else:remaining.append(g)
        # A later bridge can connect groups already traversed.
        changed=True
        while changed:
            changed=False
            keep=[]
            for g in remaining:
                if seen.intersection(p for x in g for p in periods(x)):
                    current+=g;seen.update(p for x in g for p in periods(x));changed=True
                else:keep.append(g)
            remaining=keep
        groups=remaining+[current]
    return groups

def placebo_plan(events):
    occupied={p for e in events for p in periods(e)}
    return [(f"{y}-Q{q}",f"{y+1}-Q{q}") for start,end,q in WINDOWS for y in range(start,end)
            if not {f"{y}-Q{q}",f"{y+1}-Q{q}"}.intersection(occupied)]

def history_periods(y,q,censored):
    return [f"{yr}-Q{q}" for yr in range(1990,y-1) if f"{yr}-Q{q}" not in censored]

def test_pair(pre,event,w):
    a=spectral(pre,w);b=spectral(event,w)
    return a,b-a,np.isfinite(a)&np.isfinite(b)

def fit_transfer(train_data,test_data,shape,axis,buffer):
    """Stack only the specified event groups, then split their locations."""
    if not train_data or not test_data:return []
    trn=sum(len(d["y"]) for d in train_data)
    all_data=train_data+test_data
    if not trn or not sum(len(d["y"]) for d in test_data):return []
    x=np.concatenate([d["x"] for d in all_data]);y=np.concatenate([d["y"] for d in all_data])
    coord=np.concatenate([d["c"] if axis=="east-west" else d["r"] for d in all_data])
    span=shape[1] if axis=="east-west" else shape[0]
    eligible_train=np.arange(len(y))<trn
    preds={m:np.full(len(y),np.nan) for m in MODELS};ref=np.full(len(y),np.nan)
    rows=[]
    for fold,sptrain,sptest in splits(coord,span,buffer):
        train=eligible_train&sptrain;test=~eligible_train&sptest
        nt,nv=int(train.sum()),int(test.sum())
        if nt<100 or nv<30:
            rows.append({"fold":fold+1,"model":"all","train_n":nt,"test_n":nv,"status":"insufficient_support","rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_full":None});continue
        ref[test]=y[train].mean()
        mvals={}
        for name,cols in MODELS.items():
            p=design_ridge(x[:,cols],y,train,test);preds[name][test]=p;mvals[name]=metrics(y[test],p,ref[test])
        for name,m in mvals.items():rows.append({"fold":fold+1,"model":name,"train_n":nt,"test_n":nv,"status":"evaluated",**m,"rmse_change_vs_full":m["rmse"]-mvals["full"]["rmse"]})
    # Group-wise pooled metrics for each held event; never mix overlapping target responses.
    start=trn
    for d in test_data:
        sl=slice(start,start+len(d["y"]));start+=len(d["y"])
        rr=ref[sl];actual=y[sl];ok=np.isfinite(rr)
        if not len(actual) or not ok.all():
            rows.append({"held_event":d["id"],"fold":"pooled","model":"all","train_n":None,"test_n":int(ok.sum()),"status":"incomplete_folds","rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_full":None});continue
        v={name:metrics(actual,p[sl],rr) for name,p in preds.items()}
        for name,m in v.items():rows.append({"held_event":d["id"],"fold":"pooled","model":name,"train_n":None,"test_n":len(actual),"status":"evaluated",**m,"rmse_change_vs_full":m["rmse"]-v["full"]["rmse"]})
    return rows

def compare_placebos(pairs,blocks,season):
    if not pairs:return [],0
    common=np.logical_and.reduce([np.isfinite(d["delta"]) for d in pairs])
    rows=[]
    for d in pairs:
        value=d["delta"];n=int(common.sum())
        values=[value,np.abs(value),(value<=-.05).astype(float),(value<=-.10).astype(float),(np.abs(value)>=.10).astype(float)]
        r=paired_block_estimates(common,blocks,values,f"placebo/{season}/{d['id']}",20)
        for label,est in zip(("mean change","mean absolute change","fraction decline >=0.05","fraction decline >=0.10","fraction absolute change >=0.10"),r["estimates"]):
            rows.append({"season":season,"kind":d["kind"],"transition":d["id"],"periods":" to ".join(d["periods"]),"metric":label,"n":n,"blocks":r["blocks"],"status":r["status"],**est})
    return rows,int(common.sum())

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root)
    out=root/"data/event-validation"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True)
    weights=sm["config"]["weights"];entries=sm["periods"];sources={};cache={};scores={}
    def load(p):
        if p not in cache:
            e=entries.get(p,{})
            if e.get("status")!="sampled":return None
            sources[p]=e["sha256"];cache[p]=read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"])
        return cache[p]
    def score(p):
        if p not in scores:
            d=load(p)
            if d is None:return None
            scores[p]=spectral(d,weights)
        return scores[p]
    tm=json.loads((hp/"terrain-source.json").read_text())
    if tm["grid"]!=g or digest(hp/"terrain.npz")!=tm["archive_sha256"] or tm["flowlines_sha256"]!=sm["flowlines_sha256"]:raise ValueError("Terrain provenance mismatch")
    with np.load(hp/"terrain.npz",allow_pickle=False) as f:t={k:f[k] for k in f.files}
    def event_data(e,censor):
        y=int(e["quarter"][:4]);q=int(e["quarter"][-1]);p=periods(e)
        a,b=score(p[0]),score(p[1])
        if a is None or b is None:return None
        history={k:v for k in history_periods(y,q,censor) if (v:=score(k)) is not None}
        n,hm,sd,_=history_stats(history,mask.shape)
        features=[a,t["elevation_m"],t["slope_deg"],t["relative_stream_elevation_m"],np.log1p(t["stream_distance_m"]),hm,sd]
        valid=np.isfinite(b)&np.logical_and.reduce([np.isfinite(v) for v in features])
        r,c=np.nonzero(valid)
        return {"id":e["id"],"x":np.stack([v[valid] for v in features],axis=1).astype(float),"y":(b-a)[valid],"r":r,"c":c,"history":list(history)}
    events=cfg["events"];groups=groups_of_events(events);rows=[];fold_plan=[]
    for held in groups:
        heldids={e["id"] for e in held};censor={p for e in held for p in periods(e)}
        quarters={int(e["quarter"][-1]) for e in held}
        if len(quarters)!=1:raise ValueError("Mixed-season overlapping group requires explicit protocol")
        q=quarters.pop()
        if q==3:
            training=[e for e in events if e["id"] not in heldids and e["quarter"].endswith("Q3")]
            scenario="Q3 retrospective transfer"
        else:
            training=[e for e in events if e["id"] not in heldids and e["quarter"].endswith("Q3")]
            scenario="cross-season sensitivity (Q3 to Q1 freeze)"
        train=[d for e in training if (d:=event_data(e,censor)) is not None]
        test=[d for e in held if (d:=event_data(e,censor)) is not None]
        group="+".join(sorted(heldids))
        fold_plan.append({"held_group":group,"scenario":scenario,"held_events":sorted(heldids),"training_events":[d["id"] for d in train],"censored_periods":sorted(censor),"training_history":{d["id"]:d["history"] for d in train},"held_history":{d["id"]:d["history"] for d in test},"held_centers":{d["id"]:len(d["y"]) for d in test}})
        if len(test)!=len(held) or len(train)!=len(training):continue
        for axis,buffer in [("east-west",10),("north-south",20)]:
            for r in fit_transfer(train,test,mask.shape,axis,buffer):
                rows.append({"held_group":group,"scenario":scenario,"axis":axis,"buffer_m":buffer*120,"held_event":r.get("held_event","group"),**r})
    placebo_pairs=placebo_plan(events);placebo_status=[];pair_rows=[];cohorts={}
    for q in (1,3):
        pairs=[]
        for e in events:
            if not e["quarter"].endswith(f"Q{q}"):continue
            p=periods(e)[:2];a,b=score(p[0]),score(p[1])
            if a is not None and b is not None:pairs.append({"id":e["id"],"kind":"catalogued event","periods":p,"delta":b-a})
        for p in placebo_pairs:
            if not p[0].endswith(f"Q{q}"):continue
            a,b=score(p[0]),score(p[1]);status="ready" if a is not None and b is not None else "missing"
            placebo_status.append({"periods":list(p),"status":status})
            if status=="ready":pairs.append({"id":"/".join(p),"kind":"placebo candidate","periods":p,"delta":b-a})
        if not any(d["kind"]=="placebo candidate" for d in pairs):continue
        rr,n=compare_placebos(pairs,block_ids(mask.shape,20),f"Q{q}");pair_rows+=rr
        cohorts[f"Q{q}"]={"centers":n,"event_transitions":sum(d["kind"]=="catalogued event" for d in pairs),"placebo_transitions":sum(d["kind"]=="placebo candidate" for d in pairs)}
    report={"transfer_scope":TRANSFER_SCOPE,"placebo_scope":PLACEBO_SCOPE,"fold_plan":fold_plan,"transfer_rows":rows,"placebo_rows":pair_rows,"placebo_status":placebo_status,"placebo_cohorts":cohorts,"source_sha256":{"landsat":sources,"terrain":tm["archive_sha256"]}}
    json_write(out/"report.json",report)
    transfer_keys=["held_group","scenario","axis","buffer_m","held_event","fold","model","train_n","test_n","status","rmse","mae","skill_vs_training_mean","rmse_change_vs_full"]
    control_keys=["season","kind","transition","periods","metric","n","blocks","status","mean","lower","upper"]
    for name,data,keys in [("transfer.csv",rows,transfer_keys),("placebos.csv",pair_rows,control_keys)]:
        with (out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(data)
    pooled=[r for r in rows if r["fold"]=="pooled"]
    selected=[r for r in pair_rows if r["metric"] in ("mean change","fraction decline >=0.10")]
    json_write(out/"summary.json",{"fold_plan":fold_plan,"pooled":pooled,"placebo_cohorts":cohorts,"placebo_status":placebo_status,"placebo_comparison":selected})
    def cell(v):return "—" if v is None else html.escape(f"{v:.5f}" if isinstance(v,float) else str(v))
    def table(rs,keys):
        if not rs:return "<p>Awaiting eligible observations.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+cell(r.get(k))+'</td>' for k in keys)+'</tr>' for r in rs)+'</tbody></table></div>'
    p=f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Event transfer and placebo validation | DeepCanopy</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../multi-event/clear-creek/index.html">Multi-disturbance research</a><h1>Unseen-event transfer and placebo comparisons</h1><h2>Event and spatial holdout</h2><p>{html.escape(TRANSFER_SCOPE)}</p><p>Positive drop-history ΔRMSE means held-out error increased after removal. Negative skill means worse than the training-mean predictor.</p>{table(pooled,["held_event","scenario","axis","model","status","test_n","rmse","skill_vs_training_mean","rmse_change_vs_full"])}<h2>Predeclared placebo comparisons</h2><p>{html.escape(PLACEBO_SCOPE)}</p>{table(selected,["season","kind","transition","metric","n","mean","lower","upper"])}<p><a href="transfer.csv">All transfer folds (CSV)</a> · <a href="placebos.csv">All placebo metrics (CSV)</a> · <a href="report.json">Censored dates, methods and provenance (JSON)</a></p></main></body></html>"""
    (out/"index.html").write_text(p,encoding="utf-8")
    print("Event transfer",len(rows),"rows; placebo",len(pair_rows),"rows",flush=True)
    return report
if __name__=="__main__":build()
