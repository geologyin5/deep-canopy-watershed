"""Amazon-matched reference windows on the existing Texas systematic sample grid.

Only dates and minimum paired years are mirrored. Texas stays quarterly, with
its own QA, NDVI threshold, grid and land screening. No source archives mutate.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]

def reference_config(root=ROOT):
    return json.loads((root/"config/reference-windows.json").read_text())

def read_samples(root,entry,keys,shape):
    path=(root/entry["archive"]).resolve()
    if not path.is_relative_to(root.resolve()) or hashlib.sha256(path.read_bytes()).hexdigest()!=entry["sha256"]:
        raise ValueError("Reference archive checksum mismatch")
    with np.load(path,allow_pickle=False) as data:
        arrays={k:data[k] for k in keys}
    if any(a.shape!=tuple(shape) for a in arrays.values()):
        raise ValueError("Reference archive grid mismatch")
    return arrays

def accumulate(samples,shape,weights,min_ndvi,minimum):
    n=np.zeros(shape,dtype=np.int16); nd=np.zeros(shape); score=np.zeros(shape)
    for a,b in samples:
        v=np.isfinite(a)&np.isfinite(b)
        n+=v
        nd+=np.where(v,a,0)
        score+=np.where(v,weights[0]*a+weights[1]*b,0)
    result=np.full(shape,np.nan)
    mean_nd=np.divide(nd,n,out=np.zeros(shape),where=n>0)
    mean_score=np.divide(score,n,out=np.zeros(shape),where=n>0)
    eligible=(n>=minimum)&(mean_nd>=min_ndvi)&(mean_score>0)
    result[eligible]=mean_score[eligible]
    return result

def season_references(root,manifest,cfg,quarter):
    """No numerical reference until every year of that window is resolved."""
    shape=manifest["grid"]["shape"]; settings=manifest["config"]
    entries=manifest["periods"]; sources={}; cached={}
    refs={}; readiness={}
    for w in cfg["windows"]:
        periods=[f"{y}-Q{quarter}" for y in range(w["start"],w["end"]+1)]
        done=[p for p in periods if entries.get(p,{}).get("status") in ("sampled","no_eligible_scenes","no_valid_samples")]
        sampled=[p for p in periods if entries.get(p,{}).get("status")=="sampled"]
        record={"resolved":len(done),"total":len(periods),"sampled":len(sampled),"minimum":w["min_obs"],"eligible_centers":None,
                "status":"pending" if len(done)<len(periods) else "insufficient_sampled_years"}
        if len(done)==len(periods) and len(sampled)>=w["min_obs"]:
            for p in sampled:
                if p not in cached:
                    e=entries[p]; d=read_samples(root,e,("ndvi","nbr"),shape);cached[p]=(d["ndvi"],d["nbr"]);sources[p]=e["sha256"]
            ref=accumulate((cached[p] for p in sampled),shape,settings["weights"],settings["baseline_ndvi_min"],w["min_obs"])
            refs[w["id"]]=ref; record["eligible_centers"]=int(np.isfinite(ref).sum())
            record["status"]="ready" if record["eligible_centers"] else "no_eligible_centers"
        readiness[w["id"]]=record
    return refs,readiness,sources

def target_resistance(arrays,refs,cfg,weights):
    """Identical target support, plus an intersection across all four references."""
    a,b=arrays["ndvi"],arrays["nbr"]
    target=weights[0]*a+weights[1]*b
    valid=arrays["all"]&np.isfinite(a)&np.isfinite(b)&np.isfinite(arrays["water"])&(arrays["water"]==0)
    individual={}
    for k,ref in refs.items():
        r=np.full(a.shape,np.nan); ok=valid&np.isfinite(ref)&(ref>0)
        r[ok]=np.clip(target[ok]/ref[ok],0,1);individual[k]=r
    common={}
    if all(w["id"] in individual for w in cfg["windows"]):
        mask=np.logical_and.reduce([np.isfinite(individual[w["id"]]) for w in cfg["windows"]])
        common={k:np.where(mask,v,np.nan) for k,v in individual.items()}
    return individual,common

def summarize(array,zone,base=None):
    valid=zone&np.isfinite(array); v=array[valid]; n=v.size
    result={"n":int(n),"mean":float(v.mean()) if n else None,
            "saturation_fraction":float(np.mean(v==1)) if n else None,
            "mean_delta":None,"mean_abs_delta":None}
    if n and base is not None:
        if not np.array_equal(valid,zone&np.isfinite(base)):raise ValueError("Nonidentical comparison support")
        delta=v-base[valid];result.update(mean_delta=float(delta.mean()),mean_abs_delta=float(np.abs(delta).mean()))
    return result

def build(root,cfg):
    sat=root/"data/satellite"/cfg["watershed"]; path=sat/"manifest.json"
    if not path.exists():return {"config":cfg,"status":"waiting_for_archive","readiness":{},"rows":[],"sources":{}}
    m=json.loads(path.read_text()); weights=m["config"]["weights"]; shape=m["grid"]["shape"]; sources={}; ready={}; rows=[]
    # Reuse each seasonal historical set for all evaluation quarters of that season.
    for season in range(1,5):
        refs,progress,hashes=season_references(sat,m,cfg,season);ready[str(season)]=progress;sources.update(hashes)
        for p,e in sorted(m["periods"].items()):
            if p[-1]!=str(season) or int(p[:4])<cfg["evaluation_first_year"] or e["status"]!="sampled":continue
            keys=["ndvi","nbr","water","all"]+[f"within_{v}m" for v in m["config"]["riparian_buffers_m"]]
            arrays=read_samples(sat,e,keys,shape);sources[p]=e["sha256"]
            individual,common=target_resistance(arrays,refs,cfg,weights)
            for zone in keys[3:]:
                for w in cfg["windows"]:
                    k=w["id"]
                    for support,data in [("individual",individual),("common",common)]:
                        if k not in data:
                            result={"n":0,"mean":None,"saturation_fraction":None,"mean_delta":None,"mean_abs_delta":None}
                            status="waiting_for_reference" if support=="individual" else "waiting_for_all_references"
                        else:
                            result=summarize(data[k],arrays[zone],common.get(cfg["primary"]) if support=="common" else None)
                            status="ready" if result["n"] else "no_eligible_centers"
                        rows.append({"quarter":p,"zone":zone,"reference":k,"support":support,"status":status,**result})
    return {"status":("ready" if any(r["status"]=="ready" for r in rows) else "waiting_for_reference") if rows else "waiting_for_evaluation_quarters","config":cfg,"manifest_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"settings":{"weights":weights,"baseline_ndvi_min":m["config"]["baseline_ndvi_min"],"spacing_m":m["config"]["spacing_m"]},"readiness":ready,"rows":rows,"sources":sources}

def main():
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);args=p.parse_args()
    report=build(ROOT,reference_config());args.output.mkdir(parents=True,exist_ok=True)
    (args.output/"report.json").write_text(json.dumps(report,allow_nan=False,separators=(",",":"))+"\n")
    with (args.output/"comparison.csv").open("w",newline="") as f:
        keys=["quarter","zone","reference","support","status","n","mean","saturation_fraction","mean_delta","mean_abs_delta"]
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(report["rows"])
    print(report["status"],len(report["rows"]),"reference comparison rows")
if __name__=="__main__":main()
