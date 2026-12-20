"""Experimental attribution evidence and retrospective ecological-memory forecast.

No causal labels or forecasts outside the observed holdout. Existing CDR unchanged.
Same-calendar-quarter annual lags, strict finite dry support, fixed time/space split.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from pyproj import Transformer
from rasterio.transform import Affine
from scripts.collect_watershed import ROOT
from scripts.landscape_research import setup, archive_manifest, load_cover
from scripts.reference_study import read_samples, season_references, target_resistance

LABELS={
    1:"No threshold spectral decline",
    2:"Decline; subsequent observation unavailable",
    3:"Decline followed by near-pre-event spectral rebound",
    4:"Decline persists at next annual observation",
    5:"Decline; intermediate subsequent condition",
    6:"New QA water signal (not confirmed inundation)",
    7:"Repeated NLCD developed-class observation (conversion candidate)"
}

def dump(path,data):
    path.write_text(json.dumps(data,allow_nan=False,separators=(",",":"))+"\n")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def classify(previous,current,following,pre_water,water,mask,threshold,tolerance,covers=None):
    """Non-exclusive evidence flags, plus mutually exclusive display precedence.
    Missing following year never becomes a persistent/recovery label.
    """
    paired=mask&np.isfinite(previous)&np.isfinite(current)
    drop=paired&((previous-current)>=threshold)
    next_valid=drop&np.isfinite(following)
    rebound=next_valid&((previous-following)<=tolerance)
    persistent=next_valid&((previous-following)>=threshold)
    partial=next_valid&~rebound&~persistent
    wet=mask&np.isfinite(pre_water)&np.isfinite(water)&(pre_water==0)&(water>0)
    cover_known=np.zeros(mask.shape,bool);conversion=cover_known.copy()
    if covers is not None:
        pre,now,nxt,vegetation,developed=covers
        cover_known=mask&(pre>0)&(now>0)&(nxt>0)
        conversion=cover_known&np.isin(pre,vegetation)&np.isin(now,developed)&np.isin(nxt,developed)
    labels=np.zeros(mask.shape,np.uint8)
    for code,sel in [(1,paired&~drop),(2,drop&~next_valid),(3,rebound),(4,persistent),(5,partial),(6,wet),(7,conversion)]:
        labels[sel]=code
    return labels,{"paired_spectral":paired,"threshold_decline":drop,"following_valid":next_valid,"rebound":rebound,"persistent":persistent,"intermediate":partial,"new_qa_water":wet,"cover_three_years":cover_known,"conversion_candidate":conversion}

def feature_grid(history,ndvi,nbr,quarter,threshold):
    """All inputs precede target; history ordered oldest -> latest."""
    h=np.asarray(history,float)
    valid=np.isfinite(h).all(axis=0)&np.isfinite(ndvi)&np.isfinite(nbr)
    state=np.stack([h[-1],ndvi,nbr,*[np.full(h.shape[1:],float(quarter==q)) for q in (2,3,4)]],axis=-1)
    # Earlier states exclude latest; recurrence uses transitions ending at last observed state.
    memory=np.stack([np.mean(1-h[:-1],axis=0),np.mean((h[:-1]-h[1:])>=threshold,axis=0),h[-1]-h[0]],axis=-1)
    return state,np.concatenate([state,memory],axis=-1),valid

def spatial_split(shape,size,stride):
    rr,cc=np.indices(shape); row=rr//size; col=cc//size
    block=row*(int(col.max())+1)+col
    # Hold out fixed columns and exclude one full adjacent column on both sides.
    mod=col%stride
    return mod==0,(mod>=2)&(mod<=stride-2),block

def ridge_fit(x,y,penalty):
    center=x.mean(axis=0); scale=x.std(axis=0);scale=np.where(scale>1e-10,scale,1)
    z=np.column_stack([np.ones(len(x)),(x-center)/scale])
    reg=np.eye(z.shape[1])*penalty;reg[0,0]=0
    beta=np.linalg.solve(z.T@z+reg,z.T@y)
    return center,scale,beta

def predict(model,x):
    center,scale,beta=model
    return np.clip(beta[0]+((x-center)/scale)@beta[1:],0,1)

def make_features(g,mask,props_fn,step):
    a=Affine(*g["transform"]); rev=Transformer.from_crs(g["epsg"],4326,always_xy=True)
    features=[];h,w=mask.shape
    for i in range(0,h,step):
        for j in range(0,w,step):
            i2,j2=min(i+step,h),min(j+step,w);sl=np.s_[i:i2,j:j2];m=mask[sl]
            if not m.any():continue
            props=props_fn(sl,m)
            ring=[list(rev.transform(*(a*p))) for p in [(j,i),(j,i2),(j2,i2),(j2,i),(j,i)]]
            features.append({"type":"Feature","geometry":{"type":"Polygon","coordinates":[ring]},"properties":props})
    return {"type":"FeatureCollection","features":features}

def classification_map(g,labels,flags,step):
    def props(sl,m):
        v=labels[sl][m]; codes,counts=np.unique(v,return_counts=True);top=codes[counts==counts.max()]
        return {"code":int(top[0]) if len(top)==1 else None,"n":int(m.sum()),"counts":{str(k):int(n) for k,n in zip(codes,counts)},
                "evidence":{k:int((a[sl]&m).sum()) for k,a in flags.items()}}
    return make_features(g,labels>0,props,step)

def skill(rows,cfg):
    """Fit only earlier years + train blocks, assess only later years + held-out blocks.
    Report paired mean absolute error, group-macro MAE, no threshold tuning.
    """
    train=[r for r in rows if r["year"]<cfg["holdout_first_year"] and r["train"].any()]
    test=[r for r in rows if r["year"]>=cfg["holdout_first_year"] and r["test"].any()]
    def describe(rr,key):
        blocks=set();years=set();n=0
        for r in rr:
            m=r[key];blocks.update(np.unique(r["block"][m]).tolist());years.add(r["year"]);n+=int(m.sum())
        return {"years":sorted(years),"blocks":len(blocks),"rows":n}
    tr,te=describe(train,"train"),describe(test,"test")
    result={"status":"insufficient_data","train":tr,"test":te,"metrics":{},"periods":[]}
    if len(tr["years"])<cfg["minimum_train_years"] or len(te["years"])<cfg["minimum_test_years"] or min(tr["blocks"],te["blocks"])<cfg["minimum_blocks"] or min(tr["rows"],te["rows"])<cfg["minimum_rows"]:return result,[]
    x=lambda key:np.concatenate([r[key][r["train"]] for r in train])
    y=x("actual")
    # No-information test gates: at least two distinct outcome values in training.
    if np.ptp(y)<1e-8:
        result["status"]="no_training_outcome_variation";return result,[]
    models={k:ridge_fit(x(k),y,cfg["ridge_penalty"]) for k in ("state","memory")}
    result["feature_names"]={"state":["previous_R","previous_NDVI","previous_NBR","Q2","Q3","Q4"],"memory":["previous_R","previous_NDVI","previous_NBR","Q2","Q3","Q4","earlier_mean_deficit","prior_threshold_decline_fraction","history_net_change"]}
    result["fitted_parameters"]={k:{"center":a.tolist(),"scale":b.tolist(),"coefficients":c.tolist()} for k,(a,b,c) in models.items()}
    result["training_positive_decline_fraction"]=float(np.mean(y>0))
    totals={k:0.0 for k in ("no_change","state","memory")};groups={};predicted=[]
    for r in test:
        m=r["test"];actual=r["actual"][m]
        forecasts={"no_change":np.zeros(len(actual)),**{k:predict(model,r[k][m]) for k,model in models.items()}}
        err={k:np.abs(v-actual) for k,v in forecasts.items()}
        for k,v in err.items():totals[k]+=float(v.sum())
        for block in np.unique(r["block"][m]):
            sel=r["block"][m]==block;key=(r["year"],int(block))
            acc=groups.setdefault(key,{"n":0,**{k:0.0 for k in totals}});acc["n"]+=int(sel.sum())
            for k,v in err.items():acc[k]+=float(v[sel].sum())
        result["periods"].append({"quarter":r["quarter"],"n":int(m.sum()),"mae":{k:float(v.mean()) for k,v in err.items()}})
        display={k:np.full(m.shape,np.nan) for k in ("actual","state","memory")}
        display["actual"][m]=actual
        for k in ("state","memory"):display[k][m]=forecasts[k]
        predicted.append((r["quarter"],m,display))
    result.update(status="retrospective_holdout_ready",group_count=len(groups),metrics={k:{"mae":v/te["rows"],"block_year_macro_mae":float(np.mean([a[k]/a["n"] for a in groups.values()]))} for k,v in totals.items()})
    result["memory_mae_improvement"]=result["metrics"]["state"]["mae"]-result["metrics"]["memory"]["mae"]
    return result,predicted

def build(root,cfg,out):
    if not 0<=cfg["rebound_tolerance"]<cfg["decline_threshold"]<=1 or cfg["history_years"]<3 or cfg["holdout_column_stride"]<4:raise ValueError("Invalid research config")
    study=json.loads((root/cfg["landscape_config"]).read_text())
    if study["watershed"]!=cfg["watershed"]:raise ValueError("Watershed mismatch")
    _,_,_,mask,g,sig=setup(root,study)
    lp=root/"data/land-cover"/cfg["watershed"];lm=archive_manifest(lp,study,g,sig)
    sp=root/"data/satellite"/cfg["watershed"];mf=sp/"manifest.json"
    refcfg=json.loads((root/study["reference_config"]).read_text())
    if cfg["reference"]!=refcfg["primary"] or cfg["evaluation_first_year"]!=refcfg["evaluation_first_year"]:raise ValueError("Reference mismatch")
    sm=json.loads(mf.read_text()) if mf.exists() else {}
    if sm and sm["grid"]!=g:raise ValueError("Grid mismatch")
    out.mkdir(parents=True,exist_ok=True)
    report={"config":cfg,"labels":LABELS,"periods":[],"reference_readiness":{},"sources":{},"land_cover_sources":{},"satellite_manifest_sha256":sha(mf) if mf.exists() else None,"land_cover_manifest_sha256":sha(lp/"manifest.json") if (lp/"manifest.json").exists() else None}
    rows=[];hold,train,block=spatial_split(mask.shape,cfg["spatial_block_samples"],cfg["holdout_column_stride"])
    lc=study["land_cover"];veg=[v for k in lc["vegetation_groups"] for v in lc["groups"][k]]
    developed=[22,23,24];blank=np.full(mask.shape,np.nan);cover_cache={}
    def cover(year):
        if year not in cover_cache:
            a=load_cover(lp,lm,year)
            if a is not None:
                if a.dtype!=np.uint8 or np.any(a[~mask]!=0) or np.any(~np.isin(a,[0]+list(map(int,lc["classes"])))):raise ValueError("Invalid land-cover archive")
                report["land_cover_sources"][str(year)]=lm["years"][str(year)]["sha256"]
            cover_cache[year]=a
        return cover_cache[year]
    for q in range(1,5):
        if not sm:break
        refs,ready,hashes=season_references(sp,sm,refcfg,q);report["reference_readiness"][str(q)]=ready[cfg["reference"]];report["sources"].update(hashes)
        years={}
        for p,e in sorted(sm["periods"].items()):
            y=int(p[:4])
            if p[-1]!=str(q) or y<cfg["evaluation_first_year"] or e["status"]!="sampled":continue
            d=read_samples(sp,e,("ndvi","nbr","water","all"),g["shape"])
            if not np.array_equal(d["all"],mask):raise ValueError("Unexpected sample mask")
            r=target_resistance(d,refs,refcfg,sm["config"]["weights"])[0].get(cfg["reference"],blank)
            years[y]=(d,r);report["sources"][p]=e["sha256"]
        for y,(d,r) in sorted(years.items()):
            p=f"{y}-Q{q}";prev=years.get(y-1);nxt=years.get(y+1)
            entry={"quarter":p,"previous_sampled":prev is not None,"following_sampled":nxt is not None,"status":"waiting_for_evidence"}
            # Cover-based evidence does not require spectral/QA data at every center,
            # but requires three consecutive independently archived annual classifications.
            cv=[cover(yr) for yr in (y-1,y,y+1)]
            labels,flags=classify(prev[1] if prev else blank,r,nxt[1] if nxt else blank,prev[0]["water"] if prev else blank,d["water"],mask,cfg["decline_threshold"],cfg["rebound_tolerance"],(*cv,veg,developed) if all(c is not None for c in cv) else None)
            entry["evidence"]={k:int(v.sum()) for k,v in flags.items()}
            entry["counts"]={str(k):int((labels==k).sum()) for k in LABELS}
            if labels.any():
                entry.update(status="evidence_available",map=p+"-evidence.geojson")
                dump(out/entry["map"],classification_map(g,labels,flags,cfg["display_block_samples"]))
            report["periods"].append(entry)
            hist=[years.get(yr) for yr in range(y-cfg["history_years"],y)]
            if not all(v is not None for v in hist):continue
            state,memory,valid=feature_grid([v[1] for v in hist],hist[-1][0]["ndvi"],hist[-1][0]["nbr"],q,cfg["decline_threshold"])
            valid &= np.isfinite(r)&mask
            # Store only rows eligible for one of the spatial folds, and compact dtype.
            if valid.any():
                rows.append({"year":y,"quarter":p,"state":state.astype(np.float32),"memory":memory.astype(np.float32),
                             "actual":np.maximum(0,hist[-1][1]-r).astype(np.float32),"train":train&valid,"test":hold&valid,"block":block})
    result,predictions=skill(rows,cfg)
    for period,m,display in predictions:
        def props(sl,z):
            return {"n":int(z.sum()),**{k:float(v[sl][z].mean()) for k,v in display.items()},"memory_error":float(np.abs(display["memory"][sl][z]-display["actual"][sl][z]).mean()),"state_error":float(np.abs(display["state"][sl][z]-display["actual"][sl][z]).mean())}
        file=period+"-holdout.geojson";dump(out/file,make_features(g,m,props,cfg["display_block_samples"]))
        for e in result["periods"]:
            if e["quarter"]==period:e["map"]=file
    report["periods"].sort(key=lambda x:x["quarter"]);report["prediction"]=result
    dump(out/"report.json",report);print(len(report["periods"]),"evaluated quarters;",result["status"],flush=True)
    return report

def main():
    p=argparse.ArgumentParser();p.add_argument("--config",type=Path,default=ROOT/"config/disturbance-research.json");p.add_argument("--output",type=Path,required=True);args=p.parse_args()
    build(ROOT,json.loads(args.config.read_text()),args.output)
if __name__=="__main__":main()
