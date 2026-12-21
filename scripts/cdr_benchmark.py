"""Matched prospective-target spectral benchmark (retrospective training, not forecast)."""
import csv, html, json
import numpy as np
from scripts.collect_watershed import ROOT,json_write
from scripts.harvey_terrain import geo_context,spectral
from scripts.reference_study import reference_config,read_samples,season_references,target_resistance
from scripts.event_validation import groups_of_events
from scripts.multi_event import periods
from scripts.harvey_model import splits,design_ridge,metrics

REF="ref_1990_1994"
MODELS={"training mean":[],"NDVI":[0,2],"NBR":[1,3],"NDVI + NBR":[0,1,2,3],
        "weighted spectral score":[4,5],"CDR":[6,7],"NDVI + NBR + reference":[0,1,2,3,8],
        "NDVI + NBR + reference + CDR":[0,1,2,3,8,6,7]}
FULL="NDVI + NBR + reference + CDR"
RAW="NDVI + NBR + reference"
SCOPE=("Benchmark predicts following-year Q3 (or Q1 for freeze) raw spectral condition, not CDR itself, using only pre-event and event-year inputs. "
       "Targets are following-year NDVI, NBR and the 0.6 NDVI + 0.4 NBR score; no same-time target leakage or following-minus-event mathematical coupling. "
       "CDR uses the completely resolved 1990–1994 reference for each season, ending before all pre-event years, with the existing eligibility rules and 0–1 clipping. "
       "All models have identical eligible observations and folds. Raw NDVI and NBR plus the historical reference score is the key matched-information comparator: "
       "CDR is a deterministic transformation of inputs, so any incremental predictive benefit with fixed linear ridge is representation-specific, not additional independent information. "
       "Fixed penalty 0.01, training-only standardization; no model tuning. Primary test holds out a whole disturbance group and buffered geographic strip together; "
       "overlapping 2023–2024 groups are wholly held out. Q3 training for Q1 freeze is cross-season sensitivity only. Secondary experiment holds out geographic strips within each event. "
       "Five strips; 1.2 km east–west primary buffer and 2.4 km north–south sensitivity. All pooled scores require complete held-out support. "
       "Later events may train earlier held-out events, so this is retrospective transfer, not a prospective operational forecast. "
       "The benchmark does not validate ecological recovery, local event intensity or Amazon transfer; spectral targets are not independent field evidence.")
def make_features(pre,event,following,ref,rc,w):
    references={REF:ref}
    ra=target_resistance(pre,references,rc,w)[0][REF]
    rb=target_resistance(event,references,rc,w)[0][REF]
    pa=spectral(pre,w);pb=spectral(event,w);future=spectral(following,w)
    arrays=[pre["ndvi"],pre["nbr"],event["ndvi"],event["nbr"],pa,pb,ra,rb,ref]
    valid=np.isfinite(future)&np.logical_and.reduce([np.isfinite(v) for v in arrays])
    r,c=np.nonzero(valid)
    return {"x":np.stack([v[valid] for v in arrays],axis=1).astype(float),"r":r,"c":c,
            "targets":{"spectral score":future[valid],"NDVI":following["ndvi"][valid],"NBR":following["nbr"][valid]}}

def compare(train,test,shape,axis,buffer,within=False):
    # For within-event benchmark the same arrays are partitioned once, never duplicated.
    data=test if within else train+test
    if not data:return []
    x=np.concatenate([e["x"] for e in data]);coord=np.concatenate([e["c"] if axis=="east-west" else e["r"] for e in data])
    if within:istrain=np.ones(len(x),bool);istest=istrain.copy();offset=0
    else:
        offset=sum(len(e["x"]) for e in train);istrain=np.arange(len(x))<offset;istest=~istrain
    span=shape[1] if axis=="east-west" else shape[0]
    rows=[]
    for target in ("spectral score","NDVI","NBR"):
        y=np.concatenate([e["targets"][target] for e in data]);ref=np.full(len(y),np.nan)
        preds={name:np.full(len(y),np.nan) for name in MODELS}
        for fold,sptrain,sptest in splits(coord,span,buffer):
            tr=istrain&sptrain;te=istest&sptest
            if int(tr.sum())<100 or int(te.sum())<30:continue
            ref[te]=y[tr].mean()
            for name,cols in MODELS.items():preds[name][te]=design_ridge(x[:,cols],y,tr,te)
        start=offset
        for e in test:
            sl=slice(start,start+len(e["x"]));start+=len(e["x"]);actual=y[sl];b=ref[sl];valid=np.isfinite(b)
            if not len(actual) or not valid.all():
                rows.append({"event":e["id"],"target":target,"model":"all","n":int(valid.sum()),"status":"incomplete_folds","rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_raw_reference":None});continue
            vals={name:metrics(actual,p[sl],b) for name,p in preds.items()}
            for name,m in vals.items():
                rows.append({"event":e["id"],"target":target,"model":name,"n":len(actual),"status":"evaluated",**m,"rmse_change_vs_raw_reference":m["rmse"]-vals[RAW]["rmse"]})
    return rows

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root)
    rc=reference_config(root);w=sm["config"]["weights"];source={};refs={};ready={};available={};readiness=[]
    for e in cfg["events"]:
        q=int(e["quarter"][-1]);p=periods(e)
        if q not in refs:
            rs,rr,h=season_references(sp,sm,rc,q);refs[q]=rs;ready[q]=rr;source.update(h)
        record={"event":e["id"],"periods":p,"reference":ready[q][REF],"status":"pending"}
        readiness.append(record)
        if REF not in refs[q] or any(sm["periods"].get(k,{}).get("status")!="sampled" for k in p):continue
        arrays=[]
        for k in p:
            v=sm["periods"][k];source[k]=v["sha256"]
            arrays.append(read_samples(sp,v,("all","ndvi","nbr","water"),g["shape"]))
        item=make_features(*arrays,refs[q][REF],rc,w);item["id"]=e["id"]
        record.update({"status":"ready" if len(item["x"]) else "no_eligible_centers","n":len(item["x"])})
        if len(item["x"]):available[e["id"]]=item
    rows=[];plans=[]
    for group in groups_of_events(cfg["events"]):
        held=[e["id"] for e in group];name="+".join(sorted(held))
        if not all(k in available for k in held):continue
        q=int(group[0]["quarter"][-1]);training=[e["id"] for e in cfg["events"] if e["id"] not in held and e["quarter"].endswith("Q3")]
        if not all(k in available for k in training):continue
        train=[available[k] for k in training];test=[available[k] for k in held]
        scenario="unseen Q3 event + space" if q==3 else "Q3 to Q1 freeze sensitivity"
        plans.append({"held_group":name,"training_events":training,"scenario":scenario})
        for axis,buffer in [("east-west",10),("north-south",20)]:
            for r in compare(train,test,mask.shape,axis,buffer):
                rows.append({"scenario":scenario,"held_group":name,"axis":axis,"buffer_m":buffer*120,**r})
            for e in test:
                for r in compare([], [e],mask.shape,axis,buffer,True):
                    rows.append({"scenario":"within-event spatial holdout","held_group":e["id"],"axis":axis,"buffer_m":buffer*120,**r})
    out=root/"data/cdr-benchmark"/cfg["watershed"];out.mkdir(parents=True,exist_ok=True)
    report={"scope":SCOPE,"reference":REF,"readiness":readiness,"fold_plan":plans,"rows":rows,"source_sha256":source}
    json_write(out/"report.json",report)
    keys=["scenario","held_group","axis","buffer_m","event","target","model","n","status","rmse","mae","skill_vs_training_mean","rmse_change_vs_raw_reference"]
    with (out/"benchmark.csv").open("w",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=keys);wr.writeheader();wr.writerows(rows)
    primary=[r for r in rows if r["axis"]=="east-west" and r["target"]=="spectral score" and r["scenario"]!="within-event spatial holdout"]
    json_write(out/"summary.json",{"reference":REF,"readiness":readiness,"primary":primary,"sensitivity":[r for r in rows if r["target"]=="spectral score" and r["model"] in (RAW,FULL,"CDR")]})
    def cell(v):return "—" if v is None else html.escape(f"{v:.5f}" if isinstance(v,float) else str(v))
    def table(data,fields):
        if not data:return "<p>Awaiting eligible reference or observations.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in fields)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+cell(r.get(k))+'</td>' for k in fields)+'</tr>' for r in data)+'</tbody></table></div>'
    page=f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>CDR benchmark | BayouWatch</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../comparative.html">Comparative research</a><h1>CDR versus conventional vegetation indices</h1><p>{html.escape(SCOPE)}</p><h2>Reference readiness</h2>{table(readiness,["event","status","n","reference"])}<h2>Primary held-out spectral condition benchmark</h2><p>Lower RMSE and MAE indicate better predictions. Negative ΔRMSE versus the raw-plus-reference model means improvement. CDR alone and raw indices on their own are also reported.</p>{table(primary,["event","scenario","model","n","rmse","mae","skill_vs_training_mean","rmse_change_vs_raw_reference"])}<p><a href="benchmark.csv">All models, targets and validation configurations (CSV)</a> · <a href="report.json">Full methodology and source checksums (JSON)</a></p></main></body></html>"""
    (out/"index.html").write_text(page,encoding="utf-8")
    print("CDR benchmark",len(rows),"rows",len(available),"events",flush=True)
    return report
if __name__=="__main__":build()
