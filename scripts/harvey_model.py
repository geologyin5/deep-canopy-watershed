"""Spatial holdout diagnostics for Harvey; separate 2023 climate context."""
import csv, datetime as dt, html, json, math
import numpy as np
from scripts.collect_watershed import ROOT, json_write
from scripts.collect_satellite import digest
from scripts.reference_study import read_samples
from scripts.landscape_research import groups, event_compare
from scripts.harvey_terrain import geo_context, spectral, history_stats

LAMBDA=.01
BUFFER=10  # 1.2 km on fixed 120 m grid
GROUPS=("terrain","proximity","history","land cover","mapped extent")
SCOPE=("Retrospective prediction of matched Q3 spectral score differences, not flood attribution or a prospective forecast. "
       "Five contiguous spatial strips withheld in turn, with a 1.2 km exclusion buffer; sensitivity uses north–south strips and a 2.4 km buffer. "
       "Fixed ridge penalty 0.01 on training-standardized features (intercept unpenalized). All competing models use identical complete-case centers and folds; "
       "drop-one-group RMSE changes measure conditional predictive contribution, not causal importance. "
       "The 2016 score is a baseline predictor and part of the disturbance difference, so mathematical coupling is possible. "
       "Historical variability excludes 2016 and uses at least five archived dry Q3 years, not a complete climatology. "
       "2016 NLCD groups, modern elevation and archived stream proximity are proxies; flood extent is a retrospective mapped indicator, outside or unknown is not confirmed dry. "
       "No independent watershed validation, statistical significance, spatial independence claim or tuned-model selection.")
NWS="https://www.weather.gov/media/hgx/climate/summary/Top%20Weather%20Events%202023.pdf"
CLIMATE_SCOPE=("2023 Q3 and April–September precipitation from the existing ERA5 regional archive. "
               "Only complete dates at all four fixed grid cells, unweighted cell mean; compared with complete available 2000–2022 years, not a standard climatological normal. "
               "Approved, unqualified USGS daily mean discharge and stage summarized separately by station, series and unit; no mixing of series, tide adjustment or missing-day imputation. "
               "Regional NWS heat and drought documentation supports context, not attribution of vegetation change.")
def design_ridge(x,y,train,test,penalty=LAMBDA):
    a=x[train];b=x[test];mu=a.mean(axis=0);sd=a.std(axis=0)
    keep=sd>1e-10
    a=(a[:,keep]-mu[keep])/sd[keep]
    b=(b[:,keep]-mu[keep])/sd[keep]
    my=y[train].mean()
    if not a.shape[1]:return np.full(len(b),my)
    beta=np.linalg.solve(a.T@a+len(a)*penalty*np.eye(a.shape[1]),a.T@(y[train]-my))
    return my+b@beta

def splits(axis,extent,buffer=BUFFER,folds=5):
    edges=np.linspace(0,extent,folds+1,dtype=int)
    for i in range(folds):
        lo,hi=edges[i:i+2]
        test=(axis>=lo)&(axis<hi)
        train=(axis<lo-buffer)|(axis>=hi+buffer)
        yield i,train,test

def metrics(actual,pred,base):
    err=actual-pred;den=np.sum((actual-base)**2)
    return {"rmse":float(np.sqrt(np.mean(err**2))),"mae":float(np.mean(np.abs(err))),
            "skill_vs_training_mean":float(1-np.sum(err**2)/den) if den>0 else None}

def evaluate(x,y,indices,feature_groups,scope,response,gridshape,axis_name,buffer):
    rows=[];column=indices[1] if axis_name=="east-west" else indices[0]
    span=gridshape[1] if axis_name=="east-west" else gridshape[0]
    names=list(feature_groups)
    all_cols=[i for k in names for i in feature_groups[k]]
    baseline=feature_groups["precondition"]
    models={"mean only":[],"2016 condition":baseline,"full":all_cols}
    for k in names:
        if k!="precondition":models["drop "+k]=[i for i in all_cols if i not in feature_groups[k]]
    predictions={m:np.full(y.shape,np.nan) for m in models}
    refs=np.full(y.shape,np.nan);valid_folds=0
    for i,train,test in splits(column,span,buffer):
        nt,nv=int(train.sum()),int(test.sum())
        if nt<100 or nv<30:
            rows.append({"population":scope,"response":response,"axis":axis_name,"buffer_m":buffer*120,"fold":i+1,"model":"all","train_n":nt,"test_n":nv,"status":"insufficient_support","rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_full":None});continue
        valid_folds+=1;refs[test]=y[train].mean()
        fold_metrics={}
        for name,cols in models.items():
            pred=design_ridge(x[:,cols],y,train,test)
            predictions[name][test]=pred;fold_metrics[name]=metrics(y[test],pred,refs[test])
        for name,v in fold_metrics.items():
            rows.append({"population":scope,"response":response,"axis":axis_name,"buffer_m":buffer*120,"fold":i+1,"model":name,"train_n":nt,"test_n":nv,"status":"evaluated",**v,"rmse_change_vs_full":v["rmse"]-fold_metrics["full"]["rmse"]})
    # No pooling when a geographically occupied fold could not be evaluated.
    ok=np.isfinite(refs);complete=valid_folds==5 and ok.all()
    if complete:
        agg={name:metrics(y,p,refs) for name,p in predictions.items()}
        for name,v in agg.items():
            rows.append({"population":scope,"response":response,"axis":axis_name,"buffer_m":buffer*120,"fold":"pooled","model":name,"train_n":None,"test_n":len(y),"status":"evaluated",**v,"rmse_change_vs_full":v["rmse"]-agg["full"]["rmse"]})
    else:
        rows.append({"population":scope,"response":response,"axis":axis_name,"buffer_m":buffer*120,"fold":"pooled","model":"all","train_n":None,"test_n":int(ok.sum()),"status":"incomplete_folds","rmse":None,"mae":None,"skill_vs_training_mean":None,"rmse_change_vs_full":None})
    return rows

def dates(year,window):
    a,b=(dt.date(year,7,1),dt.date(year,10,1)) if window=="Q3" else (dt.date(year,4,1),dt.date(year,10,1))
    return {(a+dt.timedelta(days=i)).isoformat() for i in range((b-a).days)}

def numeric(value):
    try:v=float(value)
    except (ValueError,TypeError):return None
    return v if math.isfinite(v) else None

def precipitation(rows,year,window,cells):
    expected=dates(year,window);seen={};duplicates=set()
    for r in rows:
        if r["date"] not in expected or r["cell"] not in cells:continue
        key=(r["date"],r["cell"]);v=numeric(r["precipitation_mm"])
        if key in seen:duplicates.add(key)
        seen[key]=v if v is not None and v>=0 else None
    valid=[d for d in sorted(expected) if all((d,c) not in duplicates and seen.get((d,c)) is not None for c in cells)]
    if len(valid)!=len(expected):return {"days":len(valid),"expected_days":len(expected),"mm":None,"dry_days_lt_1mm":None}
    daily=np.array([np.mean([seen[d,c] for c in cells]) for d in valid])
    return {"days":len(valid),"expected_days":len(expected),"mm":float(daily.sum()),"dry_days_lt_1mm":int((daily<1).sum())}

def hydrology(rows,year,window):
    expected=dates(year,window);series={};dupes=set()
    for r in rows:
        if r["date"] not in expected or r["approval"].lower()!="approved" or r["qualifier"].strip() or r["statistic"]!="00003" or r["parameter"] not in ("00060","00065"):continue
        v=numeric(r["value"])
        if v is None or not r["unit"] or not r["series"]:continue
        k=(r["location"],r["parameter"],r["series"],r["unit"]);data=series.setdefault(k,{})
        if r["date"] in data:dupes.add((k,r["date"]))
        data[r["date"]]=v
    out={}
    for k,data in series.items():
        v=np.array([x for d,x in data.items() if (k,d) not in dupes])
        if not len(v):continue
        out[k]={"days":int(len(v)),"expected_days":len(expected),"median":float(np.median(v)) if len(v)==len(expected) else None,"minimum":float(v.min()) if len(v)==len(expected) else None}
    return out

def climate(root,watershed):
    ep=root/"data/environment"/watershed
    m=json.loads((ep/"manifest.json").read_text());cells={x["id"] for x in m["rain_cells"]}
    if len(cells)!=4:raise ValueError("Regional ERA5 cell support changed")
    source={};rain=[];hydro=[];hdata={}
    def get(year,kind):
        e=m["years"][str(year)][kind];p=(ep/e["file"]).resolve()
        if not p.is_relative_to(ep.resolve()) or digest(p)!=e["sha256"]:raise ValueError("Climate archive checksum mismatch")
        source[f"{year}/{kind}"]=e["sha256"]
        with p.open(newline="") as f:return list(csv.DictReader(f))
    for y in range(2000,2024):
        if str(y) not in m["years"]:continue
        rr=get(y,"rainfall");hr=get(y,"hydrology")
        for window in ("Q3","April–September"):
            rain.append({"year":y,"window":window,**precipitation(rr,y,window,cells)})
            hdata[y,window]=hydrology(hr,y,window)
    summary=[]
    for window in ("Q3","April–September"):
        target=next((r for r in rain if r["year"]==2023 and r["window"]==window),None)
        hist=[r for r in rain if r["year"]<2023 and r["window"]==window and r["mm"] is not None]
        v=[r["mm"] for r in hist]; years=[r["year"] for r in hist]
        mean=float(np.mean(v)) if len(v)>=5 else None
        mm=target["mm"] if target else None
        summary.append({"window":window,"target":target,"baseline_years":years,"missing_baseline_years":[y for y in range(2000,2023) if y not in years],"baseline_mean_mm":mean,
                        "anomaly_mm":mm-mean if mm is not None and mean is not None else None,"percent_of_available_mean":100*mm/mean if mm is not None and mean else None})
        for k,val in hdata.get((2023,window),{}).items():
            comp=[(y,hdata[y,window][k]["median"]) for y in range(2000,2023) if k in hdata.get((y,window),{}) and hdata[y,window][k]["median"] is not None]
            hydro.append({"window":window,"station":k[0],"parameter":k[1],"series":k[2],"unit":k[3],**val,"comparator_years":[y for y,_ in comp],"comparator_median_of_yearly_medians":float(np.median([v for _,v in comp])) if len(comp)>=3 else None})
    return {"scope":CLIMATE_SCOPE,"regional_documentation":NWS,"rainfall_summary":summary,"rainfall_years":rain,"hydrology":hydro,"source_sha256":source}

def build(root=ROOT):
    cfg,sat,a,mask,g,sp,hp,sm,network=geo_context(root)
    sources={}
    def load(p):
        e=sm["periods"].get(p,{})
        if e.get("status")!="sampled":return None
        sources[p]=e["sha256"];return read_samples(sp,e,("all","ndvi","nbr","water"),g["shape"])
    ds=[load(p) for p in ("2016-Q3","2017-Q3","2018-Q3")]
    if any(d is None for d in ds):raise ValueError("Missing Harvey periods")
    w=sm["config"]["weights"];pre,event,post=[spectral(d,w) for d in ds]
    ok=event_compare(ds)
    history={}
    for y in range(1990,2016):
        p=f"{y}-Q3";d=load(p)
        if d is not None:history[p]=spectral(d,w)
    n,hm,sd,_=history_stats(history,mask.shape)
    tm=json.loads((hp/"terrain-source.json").read_text());lm=json.loads((hp/"land2016.json").read_text());fm=json.loads((hp/"flood2017.json").read_text())
    for name,m,sha in [("terrain",tm,None),("land2016",lm,None),("flood2017",fm,None)]:
        if m["grid"]!=g or digest(hp/(name+".npz"))!=m["archive_sha256"]:raise ValueError("Covariate provenance mismatch")
    if tm["flowlines_sha256"]!=sm["flowlines_sha256"]:raise ValueError("Terrain flowline source mismatch")
    with np.load(hp/"terrain.npz",allow_pickle=False) as f:t={k:f[k] for k in f.files}
    with np.load(hp/"land2016.npz",allow_pickle=False) as f:lc=f["land_cover"]
    with np.load(hp/"flood2017.npz",allow_pickle=False) as f:flood=f["mapped"]
    if not np.isin(flood,[0,1]).all():raise ValueError("Unexpected flood flag")
    covers=groups(lc,cfg["land_cover"]);known=np.logical_or.reduce(list(covers.values()))
    blocks={"precondition":[pre],"terrain":[t["elevation_m"],t["slope_deg"],t["relative_stream_elevation_m"]],
            "proximity":[np.log1p(t["stream_distance_m"])],"history":[sd,hm],"land cover":[v.astype(float) for v in covers.values()],
            "mapped extent":[flood.astype(float)]}
    fields=[v for vs in blocks.values() for v in vs]
    if any(v.shape!=mask.shape for v in fields):raise ValueError("Feature grid mismatch")
    valid=ok&known&np.logical_and.reduce([np.isfinite(v) for v in fields])
    feature_groups={};i=0
    for name,fs in blocks.items():feature_groups[name]=list(range(i,i+len(fs)));i+=len(fs)
    rows=[]
    for population,zone in [("all matched centers",valid),("inside mapped flood extent",valid&(flood==1))]:
        if not zone.any():continue
        idx=np.nonzero(zone);x=np.stack([v[zone] for v in fields],axis=1).astype(float)
        # Mapped extent is constant inside mapped footprint and deliberately excluded from ablations.
        fg={k:v for k,v in feature_groups.items() if population!="inside mapped flood extent" or k!="mapped extent"}
        for response,y in [("2017 minus 2016",event-pre),("2018 minus 2017",post-event)]:
            for axis,buffer in [("east-west",10),("north-south",20)]:
                rows.extend(evaluate(x,y[zone],idx,fg,population,response,mask.shape,axis,buffer))
    if not rows:raise ValueError("No model-ready complete cases")
    weather=climate(root,cfg["watershed"])
    report={"scope":SCOPE,"feature_groups":{"precondition":["2016 spectral score"],"terrain":["elevation m","slope degrees","relative stream elevation m (not HAND)"],"proximity":["log1p distance to archived stream m"],"history":["pre-2016 Q3 score SD","pre-2016 Q3 mean"],"land cover":list(covers),"mapped extent":["FEMA mapped flag"]},
            "history_periods":list(history),"eligible_centers":int(valid.sum()),"mapped_flood_eligible":int((valid&(flood==1)).sum()),"rows":rows,"climate_2023":weather,
            "source_sha256":{"landsat":sources,"terrain":tm["archive_sha256"],"land":lm["archive_sha256"],"flood":fm["archive_sha256"]}}
    json_write(hp/"model-report.json",report)
    with (hp/"model-report.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    primary=[r for r in rows if r["population"]=="all matched centers" and r["response"]=="2017 minus 2016" and r["axis"]=="east-west" and r["fold"]=="pooled"]
    json_write(hp/"model-summary.json",{"eligible_centers":report["eligible_centers"],"mapped_flood_eligible":report["mapped_flood_eligible"],"primary":primary,"pooled":[r for r in rows if r["fold"]=="pooled"],"rainfall":weather["rainfall_summary"],"hydrology":weather["hydrology"]})
    def fmt(v):
        if v is None:return "—"
        if isinstance(v,float):return f"{v:.5f}"
        return html.escape(str(v))
    def table(rs,keys):
        if not rs:return "<p>No eligible results.</p>"
        return '<div class="table-scroll"><table><thead><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in keys)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+fmt(r.get(k))+'</td>' for k in keys)+'</tr>' for r in rs)+'</tbody></table></div>'
    pooled=[r for r in rows if r["fold"]=="pooled"]
    rtable=[{"window":r["window"],"2023 mm":(r["target"] or {}).get("mm"),"available prior years":len(r["baseline_years"]),"mean mm":r["baseline_mean_mm"],"anomaly mm":r["anomaly_mm"],"% of mean":r["percent_of_available_mean"]} for r in weather["rainfall_summary"]]
    page=f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Harvey spatial prediction and 2023 climate | DeepCanopy</title><link rel="stylesheet" href="../../../assets/site.css"></head><body><main class="interior"><a href="../../../landscape.html">Landscape research</a><h1>Landscape predictors and spatial validation</h1><p>{html.escape(SCOPE)}</p><p>{int(valid.sum()):,} matched model-ready centers. {int((valid&(flood==1)).sum()):,} inside mapped extent.</p><p>Positive drop-group ΔRMSE indicates deterioration when that group is removed; negative values indicate improvement. Do not treat overlapping or correlated groups as independent effects.</p><h2>Primary held-out experiment</h2>{table(primary,["model","status","test_n","rmse","mae","skill_vs_training_mean","rmse_change_vs_full"])}<h2>All pooled comparisons and spatial sensitivity</h2>{table(pooled,["population","response","axis","buffer_m","model","status","test_n","rmse","mae","skill_vs_training_mean","rmse_change_vs_full"])}<h2>2023 climate context</h2><p>{html.escape(CLIMATE_SCOPE)}</p><p><a href="{NWS}">National Weather Service 2023 regional events report</a></p>{table(rtable,["window","2023 mm","available prior years","mean mm","anomaly mm","% of mean"])}<h3>Approved daily gauge observations</h3>{table(weather["hydrology"],["window","station","parameter","unit","days","expected_days","median","minimum","comparator_years","comparator_median_of_yearly_medians"])}<p><a href="model-report.csv">All held-out fold results (CSV)</a> · <a href="model-report.json">Methods, climate series and checksums (JSON)</a> · <a href="terrain.html">Updated recovery trajectories</a></p></main></body></html>"""
    (hp/"model.html").write_text(page,encoding="utf-8")
    print("Spatial models complete",len(rows),"rows",int(valid.sum()),"eligible centers",flush=True)
    return report

if __name__=="__main__":build()
