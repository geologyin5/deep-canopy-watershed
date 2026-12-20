"use strict";
(() => {
const finite=Number.isFinite;
const path="data/reference/clear-creek/report.json";
function selectRows(report,config){
 const {reference,quarter,zone,support,from,to}=config;
 return (report.rows||[]).filter(r=>r.reference===reference&&r.zone===zone&&r.support===support&&typeof r.quarter==="string"&&r.quarter.endsWith("-Q"+quarter)&&Number(r.quarter.slice(0,4))>=from&&Number(r.quarter.slice(0,4))<=to).sort((a,b)=>a.quarter.localeCompare(b.quarter));
}
function eligible(r){return r.status==="ready"&&Number.isInteger(r.n)&&r.n>0&&finite(r.mean)&&r.mean>=0&&r.mean<=1;}
function segments(rows){
 const result=[];let current=[];
 for(const r of rows){if(!eligible(r)){if(current.length)result.push(current);current=[];continue;}
  if(current.length&&Number(r.quarter.slice(0,4))-Number(current[current.length-1].quarter.slice(0,4))!==1){result.push(current);current=[];}
  current.push(r);
 }
 if(current.length)result.push(current);return result;
}
const keys=["quarter","zone","reference","support","status","n","mean","saturation_fraction","mean_delta","mean_abs_delta"];
const encode=v=>v==null?"":'"'+String(v).replace(/"/g,'""')+'"';
function csv(rows){return keys.join(",")+"\n"+rows.map(r=>keys.map(k=>encode(r[k])).join(",")).join("\n")+"\n";}
if(typeof module!=="undefined")module.exports={selectRows,eligible,segments,csv};
if(typeof document==="undefined")return;
const el=id=>document.getElementById(id),node=(t,v)=>{const n=document.createElement(t);if(v!==undefined)n.textContent=v;return n;};
const fmt=(v,n=3)=>finite(v)?v.toFixed(n):"Unavailable";
let report;
function setOptions(id,options,preferred){const s=el(id);s.replaceChildren(...options.map(([value,label])=>{const n=node("option",label);n.value=value;return n;}));if(options.some(([v])=>String(v)===String(preferred)))s.value=preferred;}
function config(){return {reference:el("lab-reference").value,quarter:el("lab-quarter").value,zone:el("lab-zone").value,support:el("lab-support").value,from:Number(el("lab-from").value),to:Number(el("lab-to").value)};}
function draw(rows,c){
 const target=el("lab-plot");target.replaceChildren();
 const valid=rows.filter(eligible);if(!valid.length){target.append(node("p","No eligible numerical resistance results for this selection. Check baseline readiness, change the season or choose a different reference."));return;}
 const svg=(name,attrs={},value)=>{const n=document.createElementNS("http://www.w3.org/2000/svg",name);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(value!==undefined)n.textContent=value;return n;};
 const graph=svg("svg",{viewBox:"0 0 680 290",role:"img","aria-label":"Mean CDR resistance by evaluation year, on a scale of zero to one"});
 const x=y=>60+(y-c.from)/Math.max(1,c.to-c.from)*580,y=v=>240-v*207;
 for(let i=0;i<=4;i++){const v=i/4;graph.append(svg("line",{x1:60,x2:640,y1:y(v),y2:y(v),stroke:"#d6e2d9"}),svg("text",{x:50,y:y(v)+4,"text-anchor":"end",fill:"#405c56","font-size":12},v.toFixed(2)));}
 const tick=Math.max(1,Math.ceil((c.to-c.from)/8));
 for(let yr=c.from;yr<=c.to;yr+=tick)graph.append(svg("text",{x:x(yr),y:262,"text-anchor":"middle",fill:"#405c56","font-size":12},yr));
 graph.append(svg("text",{x:60,y:18,fill:"#405c56","font-size":12},"Mean resistance (0–1)"),svg("text",{x:350,y:285,"text-anchor":"middle",fill:"#405c56","font-size":12},"Evaluation year"));
 for(const part of segments(rows)){if(part.length>1)graph.append(svg("polyline",{points:part.map(r=>x(Number(r.quarter.slice(0,4)))+","+y(r.mean)).join(" "),fill:"none",stroke:"#347e68","stroke-width":2.5}));}
 for(const r of valid){const msg=r.quarter+": mean resistance "+fmt(r.mean)+" · "+r.n.toLocaleString()+" eligible centers · "+(finite(r.saturation_fraction)?fmt(100*r.saturation_fraction,1)+"% at R = 1":"saturation unavailable");
 const dot=svg("circle",{cx:x(Number(r.quarter.slice(0,4))),cy:y(r.mean),r:6,fill:"#205d52",stroke:"#fff","stroke-width":2,tabindex:0,"aria-label":msg});dot.append(svg("title",{},msg));for(const evt of ["mouseenter","focus","click"])dot.addEventListener(evt,()=>{el("lab-hover").textContent=msg;});graph.append(dot);}
 target.append(graph);
}
function download(name,content,type){const url=URL.createObjectURL(new Blob([content],{type})),a=node("a");a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);}
function render(){
 const c=config(),ready=report.readiness?.[c.quarter]?.[c.reference];
 el("lab-readiness").textContent=ready?"Selected baseline: "+ready.resolved+" of "+ready.total+" years resolved; "+ready.sampled+" sampled. Status: "+String(ready.status).replaceAll("_"," ")+". "+(ready.eligible_centers==null?"Eligible center count not yet available.":ready.eligible_centers.toLocaleString()+" eligible reference centers."):"Reference readiness is not available for this season.";
 const invalid=!c.from||!c.to||c.from>c.to;
 const rows=invalid?[]:selectRows(report,c),valid=rows.filter(eligible);
 const last=valid.at(-1),metrics=el("lab-metrics");metrics.replaceChildren();
 for(const [v,label] of [[valid.length+" of "+rows.length,"Eligible archived quarters"],[last?fmt(last.mean):"—",last?"Latest mean · "+last.quarter:"Latest mean resistance"],[last?last.n.toLocaleString():"—",last?"Eligible centers · "+last.quarter:"Eligible centers"]]){const card=node("div");card.append(node("strong",v),node("span",label));metrics.append(card);}
 el("lab-hover").textContent="Select or focus an observation for details.";
 if(invalid){el("lab-plot").replaceChildren(node("p","Choose a valid evaluation year range; the starting year must not exceed the ending year."));}
 else draw(rows,c);
 const body=el("lab-rows");body.replaceChildren();
 for(const r of rows){const tr=node("tr");for(const v of [r.quarter,eligible(r)?fmt(r.mean):"Unavailable",r.n,eligible(r)&&finite(r.saturation_fraction)?fmt(100*r.saturation_fraction,1)+"%":"—",String(r.status).replaceAll("_"," ")])tr.append(node("td",v));body.append(tr);}
 if(!rows.length){const tr=node("tr");const td=node("td","No archived evaluation rows for this selection.");td.colSpan=5;tr.append(td);body.append(tr);}
 el("lab-csv").disabled=!rows.length;el("lab-json").disabled=invalid;
 el("lab-csv").onclick=()=>download("clear-creek-cdr-selection.csv",csv(rows),"text/csv;charset=utf-8");
 el("lab-json").onclick=()=>download("clear-creek-cdr-research-record.json",JSON.stringify({study_area:"Clear Creek–Frontal Galveston Bay hydrologic unit",report_path:path,selection:c,reference_config:report.config,settings:report.settings??null,manifest_sha256:report.manifest_sha256??null,source_hashes:report.sources??{},report_status:report.status,readiness:ready??null,rows,limitations:"Archived quarter means; spatial support can differ through time. No interpolation or causal inference."},null,2),"application/json");
}
async function start(){
 try{
 const res=await fetch(path,{cache:"no-store"});if(!res.ok)throw Error("Unavailable");report=await res.json();
 if(!Array.isArray(report.rows)||!Array.isArray(report.config?.windows)||!report.config.windows.length)throw Error("Invalid report");
 setOptions("lab-reference",report.config.windows.map(w=>[w.id,w.start+"–"+w.end+" ("+w.min_obs+" valid years required)"]),report.config.primary);
 const zones=[...new Set(report.rows.map(r=>r.zone))];setOptions("lab-zone",(zones.length?zones:["all"]).map(z=>[z,z==="all"?"All eligible centers":z.replace(/^within_(\d+)m$/,"Within $1 m of streams").replaceAll("_"," ")]),"all");
 const yrs=report.rows.map(r=>Number(r.quarter?.slice(0,4))).filter(Number.isInteger),first=Number(report.config.evaluation_first_year)||2014,last=Math.max(first,...yrs);
 const options=Array.from({length:last-first+1},(_,i)=>[first+i,String(first+i)]);
 setOptions("lab-from",options,first);setOptions("lab-to",options,last);
 if(report.rows.length){const latest=report.rows.map(r=>r.quarter).sort().at(-1);el("lab-quarter").value=latest.slice(-1);}
 for(const id of ["lab-reference","lab-quarter","lab-zone","lab-support","lab-from","lab-to"])el(id).addEventListener("change",render);
 el("lab-content").hidden=false;el("lab-status").textContent="Published reference report · "+report.rows.length.toLocaleString()+" analysis rows (including unavailable results).";render();
 }catch{el("lab-content").hidden=true;el("lab-status").textContent="Research report unavailable. It is generated during website publication. Browse the data catalogue or check the detailed baseline study for collection progress.";}
}
start();
})();
