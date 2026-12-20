"""Read-only archive matching; generates exploratory and held-out screening outputs."""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
from pyproj import Transformer
from scripts.reference_study import reference_config, season_references, target_resistance

ROOT = Path(__file__).resolve().parents[1]
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verified(root, name, expected):
    p=(root/name).resolve()
    if not p.is_relative_to(root.resolve()) or sha(p)!=expected:
        raise ValueError(f"Archive integrity failure: {name}")
    return p

def period(date):
    d=dt.date.fromisoformat(date)
    return f"{d.year}-Q{(d.month-1)//3+1}"

def num(v):
    try:
        n=float(v)
        return n if math.isfinite(n) else None
    except (TypeError,ValueError):
        return None

def collect_field(path, outcomes, allowed_stations, quarters):
    """Exact outcome/fraction/unit/media strata; one median per station-day then quarter."""
    lookup={(x["characteristic"],x["fraction"],x["unit"]):x["id"] for x in outcomes}
    groups=defaultdict(dict)
    counts=Counter()
    with path.open(newline="",encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            p=period(r["ActivityStartDate"])
            if p not in quarters: continue
            counts["quarter_source_rows"]+=1
            station=r["MonitoringLocationIdentifier"]
            outcome=lookup.get((r["CharacteristicName"],r["ResultSampleFractionText"],r["ResultMeasure/MeasureUnitCode"]))
            if station not in allowed_stations or not outcome:
                counts["not_selected_station_or_exact_outcome"]+=1; continue
            val=num(r["ResultMeasureValue"])
            if (r["ResultStatusIdentifier"]!="Final" or r["ResultDetectionConditionText"].strip()
                or r["MeasureQualifierCode"].strip() or val is None or val<0
                or r["ResultValueTypeName"]!="Actual" or not r["ActivityMediaName"].strip()
                or not r["ActivityIdentifier"].strip()):
                counts["excluded_quality_or_value"]+=1; continue
            # Exact duplicates collapsed; repeated distinct values within day all contribute to day median.
            day=r["ActivityStartDate"]
            key=(station,p,outcome,r["ActivityMediaName"],day)
            identity=(r["ActivityIdentifier"],val)
            if identity in groups[key]:
                counts["exact_duplicates"]+=1; continue
            groups[key][identity]=val
            counts["accepted_records"]+=1
    days=defaultdict(list)
    for (station,p,o,media,d),values in groups.items():
        days[station,p,o,media].append((d,float(np.median(list(values.values()))),len(values)))
    result=[]
    for (station,p,o,media),observations in sorted(days.items()):
        result.append({"station":station,"quarter":p,"outcome":o,"media":media,
                       "value":float(np.median([s[1] for s in observations])),
                       "field_days":len(observations),"field_records":sum(s[2] for s in observations),
                       "first_date":min(s[0] for s in observations),"last_date":max(s[0] for s in observations)})
    return result,dict(counts)

def local_stats(arrays,zone,min_n,min_fraction,cdr_fraction):
    # Water flag is conservative: only sample centers observed as non-water in all available QA observations.
    ndvi,nbr,water=arrays["ndvi"],arrays["nbr"],arrays["water"]
    observed=zone & np.isfinite(ndvi)&np.isfinite(nbr)&np.isfinite(water)
    n=int(zone.sum()); observed_n=int(observed.sum())
    land=observed & (water==0)
    land_n=int(land.sum())
    good=land_n>=min_n and n>0 and observed_n/n>=min_fraction
    out={"zone_n":n,"observed_n":observed_n,"land_n":land_n,
         "observed_fraction":round(observed_n/n,4) if n else None,
         "ndvi":float(ndvi[land].mean()) if good else None,
         "nbr":float(nbr[land].mean()) if good else None,"cdr":None,"cdr_n":0}
    if good and "cdr" in arrays:
        mask=land & np.isfinite(arrays["cdr"])
        out["cdr_n"]=int(mask.sum())
        if out["cdr_n"]>=min_n and out["cdr_n"]/land_n>=cdr_fraction:
            out["cdr"]=float(arrays["cdr"][mask].mean())
    return out

def rank(a):
    a=np.asarray(a); order=np.argsort(a,kind="stable")
    out=np.empty(len(a),float); i=0
    while i<len(a):
        j=i+1
        while j<len(a) and a[order[i]]==a[order[j]]: j+=1
        out[order[i:j]]=(i+j-1)/2+1; i=j
    return out

def spearman(x,y):
    if len(x)<2 or np.ptp(x)==0 or np.ptp(y)==0: return None
    return float(np.corrcoef(rank(x),rank(y))[0,1])

def holdout(rows, cfg, use_cdr=False, stations=None, split="time"):
    """Fixed newest-year holdout. No learning or tuning on the test labels.
    Compare same rows and same split across models; baseline seasonal intercept only.
    Restrict CDR evaluation to post-reference years upstream.
    """
    keys=["ndvi","nbr"]+(["cdr"] if use_cdr else [])
    rows=[r for r in rows if r["field_days"]>=cfg["min_model_field_dates"] and all(r[k] is not None for k in keys)]
    years=sorted({int(r["quarter"][:4]) for r in rows})
    result={"status":"insufficient_data","rows":len(rows),"years":years,"split":split}
    if not years:return result
    if split=="time":
        train=[r for r in rows if int(r["quarter"][:4])<years[-1]]
        test=[r for r in rows if int(r["quarter"][:4])==years[-1]]
        result["test_year"]=years[-1]
    elif split=="space":
        def block(st):
            return f"{math.floor(st['x']/cfg['spatial_block_m'])},{math.floor(st['y']/cfg['spatial_block_m'])}"
        # Fixed split depends only on positions, not outcomes or sample counts.
        hold={sid for sid,st in stations.items() if int(hashlib.sha256(block(st).encode()).hexdigest(),16)%3==0}
        test=[r for r in rows if r["station"] in hold]
        train=[r for r in rows if r["station"] not in hold and all(
            math.hypot(stations[r["station"]]["x"]-stations[sid]["x"],stations[r["station"]]["y"]-stations[sid]["y"])>2*r["radius_m"] for sid in hold)]
        result["test_station_ids"]=sorted(hold)
    else: raise ValueError("Unknown split")
    train_years=sorted({int(r["quarter"][:4]) for r in train})
    result.update({"train_rows":len(train),"test_rows":len(test),"train_years":train_years,
                   "train_stations":len({r["station"] for r in train}),"test_stations":len({r["station"] for r in test}),
                   "train_station_ids":sorted({r["station"] for r in train}),"evaluated_test_station_ids":sorted({r["station"] for r in test})})
    if (len(train_years)<cfg["minimum_train_years"] or len(train)<cfg["minimum_train_rows"]
        or len(test)<cfg["minimum_test_rows"] or min(result["train_stations"],result["test_stations"])<cfg["minimum_stations"]):
        return result
    def design(rr,features):
        return np.array([[1,*[int(r["quarter"][-1]==q) for q in ("2","3","4")],*[r[k] for k in features]] for r in rr],float)
    y=np.array([r["value"] for r in train]); actual=np.array([r["value"] for r in test])
    if not {r["quarter"][-1] for r in test}.issubset({r["quarter"][-1] for r in train}):
        result["status"]="unseen_test_season"; return result
    predictions={}
    for label,features in [("seasonal",[]),("spectral",["ndvi","nbr"])]+([("spectral_cdr",keys)] if use_cdr else []):
        x=design(train,features); z=design(test,features)
        # Drop absent quarter dummies; reject rank-deficient spectral features instead of masking them.
        keep=np.array([True]+[bool(np.ptp(x[:,i])) for i in range(1,4)]+[True]*len(features))
        if np.linalg.matrix_rank(x[:,keep])!=int(keep.sum()):
            result["status"]="rank_deficient"; return result
        coef=np.linalg.lstsq(x[:,keep],y,rcond=None)[0]
        pred=z[:,keep]@coef
        predictions[label]={"mae":float(np.mean(np.abs(pred-actual))),"rmse":float(np.sqrt(np.mean((pred-actual)**2)))}
    result.update({"status":"held_out_evaluation","models":predictions})
    return result

def build(root, cfg):
    w=root/"data/watersheds"/cfg["watershed"]; s=root/"data/satellite"/cfg["watershed"]
    wm=json.loads((w/"manifest.json").read_text())
    if not (s/"manifest.json").exists():
        return {"status":"waiting_for_satellite","rows":[],"models":[],"outcomes":cfg["outcomes"],"config":cfg}
    sm=json.loads((s/"manifest.json").read_text())
    if sm["boundary_sha256"]!=sha(w/"boundary.geojson"): raise ValueError("Satellite boundary differs from field archive")
    stations={}
    for f in json.loads((w/"stations.geojson").read_text())["features"]:
        p=f["properties"]; sid=p["MonitoringLocationIdentifier"]
        if sid not in wm["priority_station_ids"]:continue
        datum=p.get("HorizontalCoordinateReferenceSystemDatumName","")
        crs={"NAD83":4269,"WGS84":4326,"WGS 84":4326}.get(datum)
        if not crs or f["geometry"]["type"]!="Point":continue
        lon,lat=f["geometry"]["coordinates"]
        x,y=Transformer.from_crs(crs,sm["grid"]["epsg"],always_xy=True).transform(lon,lat)
        stations[sid]={"name":p["MonitoringLocationName"],"lon":lon,"lat":lat,"x":x,"y":y,"datum":datum}
    entries={p:e for p,e in sm["periods"].items() if e["status"]=="sampled"}
    fields=[]; audit=Counter(); source={}
    for year,e in sorted(wm["years"].items()):
        quarters={p for p in entries if p[:4]==year}
        if not quarters:continue
        path=verified(w,e["file"],e["sha256"])
        rows,counts=collect_field(path,cfg["outcomes"],stations,quarters)
        fields.extend(rows); audit.update(counts); source[year]=e["sha256"]
    c=sm["config"]; grid=sm["grid"]; a,b,x0,d,e,y0=grid["transform"]
    jj,ii=np.indices(grid["shape"]); x=a*(ii+.5)+b*(jj+.5)+x0; y=d*(ii+.5)+e*(jj+.5)+y0
    rows=[]; local={}; satellite_sources={}; ref_cfg=reference_config(root); reference_cache={}
    for p in sorted({r["quarter"] for r in fields}):
        entry=entries[p]
        with np.load(verified(s,entry["archive"],entry["sha256"]),allow_pickle=False) as data:
            arrays={k:data[k] for k in ["ndvi","nbr","water","all",f"within_{cfg['riparian_distance_m']}m"]}
        if any(v.shape!=tuple(grid["shape"]) for v in arrays.values()):raise ValueError("Satellite grid size mismatch")
        satellite_sources[p]=entry["sha256"]
        # All four Amazon-date windows use identical common target support.
        common={}
        if int(p[:4])>=ref_cfg["evaluation_first_year"]:
            season=int(p[-1])
            if season not in reference_cache:
                reference_cache[season]=season_references(s,sm,ref_cfg,season)
            refs,readiness,hashes=reference_cache[season]
            satellite_sources.update(hashes)
            _,common=target_resistance(arrays,refs,ref_cfg,c["weights"])
            if ref_cfg["primary"] in common:arrays["cdr"]=common[ref_cfg["primary"]]
        for sid in sorted({r["station"] for r in fields if r["quarter"]==p}):
            st=stations[sid]; distance=(x-st["x"])**2+(y-st["y"])**2
            for radius in cfg["radii_m"]:
                zone=arrays["all"] & arrays[f"within_{cfg['riparian_distance_m']}m"] & (distance<=radius**2)
                stats=local_stats(arrays,zone,cfg["min_land_samples"],cfg["min_observed_fraction"],cfg["min_cdr_land_fraction"])
                for win in ref_cfg["windows"]:
                    if win["id"]==ref_cfg["primary"]:continue
                    key="cdr_"+win["id"];stats[key]=None
                    if stats["cdr"] is not None:
                        alt=local_stats({**arrays,"cdr":common[win["id"]]},zone,cfg["min_land_samples"],cfg["min_observed_fraction"],cfg["min_cdr_land_fraction"])
                        stats[key]=alt["cdr"]
                local[sid,p,radius]=stats
    for f in fields:
        if f["field_days"]<cfg["min_field_dates"]:continue
        for radius in cfg["radii_m"]:
            rows.append({**f,"radius_m":radius,**local[f["station"],f["quarter"],radius]})
    grouped=defaultdict(list)
    for r in rows: grouped[r["outcome"],r["media"],r["radius_m"]].append(r)
    models=[]
    for (o,m,radius),rr in sorted(grouped.items()):
        for split in ["time","space"]:
            models.append({"outcome":o,"media":m,"radius_m":radius,"comparison":"spectral",**holdout(rr,cfg,False,stations,split)})
            keys=["cdr" if w["id"]==ref_cfg["primary"] else "cdr_"+w["id"] for w in ref_cfg["windows"]]
            complete=[r for r in rr if all(r[k] is not None for k in keys)]
            for win,key in zip(ref_cfg["windows"],keys):
                alt=[{**r,"cdr":r[key]} for r in complete]
                models.append({"outcome":o,"media":m,"radius_m":radius,"comparison":"cdr_increment","reference":win["id"],**holdout(alt,cfg,True,stations,split)})
    return {"status":"ready" if rows else "waiting_for_overlap","config":cfg,"outcomes":cfg["outcomes"],
            "stations":stations,"rows":rows,"models":models,"screening":dict(audit),
            "sources":{"field_year_sha256":source,"satellite_period_sha256":satellite_sources,
                       "station_sha256":sha(w/"stations.geojson"),"boundary_sha256":sha(w/"boundary.geojson")},
            "reference_study":ref_cfg,"baseline":{"start":1990,"end":2013,"minimum_years":15,"weights":c["weights"],"support":"common_four_windows"}}

def main():
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);p.add_argument("--config",type=Path,default=ROOT/"config/validation.json")
    args=p.parse_args(); cfg=json.loads(args.config.read_text()); report=build(ROOT,cfg)
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/"report.json").write_text(json.dumps(report,allow_nan=False,separators=(",",":"))+"\n")
    rows=report["rows"]
    fields=list(rows[0]) if rows else ["station","quarter","outcome","media","radius_m","value","ndvi","nbr","cdr"]
    with (args.output/"matched.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    print(report["status"],len(rows),"station-quarter-outcome-radius rows")
if __name__=="__main__":main()
