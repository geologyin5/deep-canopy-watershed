"use strict";
const $=id=>document.getElementById(id);
const finite=Number.isFinite;
const fmt=(v,n=3)=>finite(v)?v.toFixed(n):"—";
const rank=xs=>xs.map(v=>{const less=xs.filter(x=>x<v).length,equal=xs.filter(x=>x===v).length;return less+(equal+1)/2;});
function rho(xs,ys){
 if(xs.length<2)return null; const a=rank(xs),b=rank(ys),mean=x=>x.reduce((s,v)=>s+v,0)/x.length;
 const am=mean(a),bm=mean(b),num=a.reduce((s,v,i)=>s+(v-am)*(b[i]-bm),0);
 const den=Math.sqrt(a.reduce((s,v)=>s+(v-am)**2,0)*b.reduce((s,v)=>s+(v-bm)**2,0));
 return den?num/den:null;
}
function make(tag,text){const el=document.createElement(tag);if(text!==undefined)el.textContent=text;return el;}
function options(select,values){const former=select.value;select.replaceChildren(...values.map(([value,label])=>{const el=make("option",label);el.value=value;return el;}));if(values.some(([v])=>v===former))select.value=former;}
function svg(tag,attrs={},label){const el=document.createElementNS("http://www.w3.org/2000/svg",tag);Object.entries(attrs).forEach(([k,v])=>el.setAttribute(k,v));if(label!==undefined)el.textContent=label;return el;}
function plot(rows,key,unit,station){
 const wrap=$("v-plot");wrap.replaceChildren();
 const good=rows.filter(r=>finite(r[key]));
 if(!good.length){wrap.append(make("p","No eligible pairs for this selection."));return;}
 const chart=svg("svg",{viewBox:"0 0 500 320",role:"img","aria-label":key.toUpperCase()+" compared with field measurements"});
 const bounds=values=>{const min=Math.min(...values),max=Math.max(...values),pad=(max-min)*.08||Math.max(Math.abs(min)*.1,.1);return[min-pad,max+pad];};
 const [lo,hi]=bounds(good.map(r=>r[key])),[bottom,top]=bounds(good.map(r=>r.value));
 const X=v=>65+v*400,Y=v=>265-v*220;
 for(let i=0;i<=4;i++){const t=i/4;chart.append(svg("line",{x1:65,y1:Y(t),x2:465,y2:Y(t),stroke:"#dce6df"}),svg("text",{x:58,y:Y(t)+4,"text-anchor":"end"},fmt(bottom+t*(top-bottom),2)),svg("text",{x:X(t),y:285,"text-anchor":"middle"},fmt(lo+t*(hi-lo),2)));}
 chart.append(svg("line",{x1:65,y1:45,x2:65,y2:265,stroke:"#8fa89b"}),svg("line",{x1:65,y1:265,x2:465,y2:265,stroke:"#8fa89b"}),svg("text",{x:265,y:308,"text-anchor":"middle"},key.toUpperCase()),svg("text",{x:65,y:22},unit));
 for(const r of good){const dot=svg("circle",{cx:X((r[key]-lo)/(hi-lo)),cy:Y((r.value-bottom)/(top-bottom)),r:7,tabindex:0});dot.append(svg("title",{},station[r.station].name+": "+fmt(r.value)+" "+unit+"; "+key+" "+fmt(r[key])));chart.append(dot);}
 wrap.append(chart);
}
let report,map,layers;
function fillTable(el,heads,records){
 const table=make("table"),tr=make("tr");for(const h of heads)tr.append(make("th",h));const thead=make("thead");thead.append(tr);table.append(thead);
 const body=make("tbody");for(const row of records){const tr=make("tr");for(const v of row)tr.append(make("td",String(v)));body.append(tr);}table.append(body);el.replaceChildren(table);
}
function render(){
 const o=report.outcomes.find(x=>x.id===$("v-outcome").value),m=$("v-media").value,q=$("v-quarter").value,radius=Number($("v-radius").value),key=$("v-index").value;
 if(!o)return;
 const rows=report.rows.filter(r=>r.outcome===o.id&&r.media===m&&r.quarter===q&&r.radius_m===radius),good=rows.filter(r=>finite(r[key]));
 const metrics=$("v-metrics");metrics.replaceChildren();
 for(const [v,label] of [[rows.length,"Station-quarter groups"],[good.length,"Eligible paired stations"],[rows.reduce((a,r)=>a+r.field_days,0),"Station sampling days"]]){
  const box=make("div");box.append(make("strong",v),make("span",label));metrics.append(box);
 }
 const corr=good.length>=report.config.min_correlation_stations?rho(good.map(r=>r[key]),good.map(r=>r.value)):null;
 $("v-correlation").textContent=finite(corr)?"Descriptive Spearman ρ = "+fmt(corr,3)+" (n="+good.length+" stations). No p-value or independence assumption.":"Spearman correlation withheld: insufficient stations or constant values.";
 $("v-message").textContent=key.startsWith("cdr")&&!good.length?"CDR unavailable for this selection: baseline or local pixel eligibility is insufficient.":good.length?"Exploratory only. Spatial association is not causation; same quarter does not mean same sampling day.":"No eligible satellite-field pairs for this selection.";
 plot(rows,key,o.unit,report.stations);
 const table=$("v-table");table.replaceChildren();const cdrKey=key.startsWith("cdr")?key:"cdr";$("v-cdr-heading").textContent="CDR · "+(cdrKey==="cdr"?"1990–2013":cdrKey.replace("cdr_ref_","").replace("_","–"));
 for(const r of rows){const tr=make("tr");for(const v of [r.station,fmt(r.value)+" "+o.unit,r.field_days,fmt(r.ndvi),fmt(r.nbr),fmt(r[cdrKey]),r.land_n+"/"+r.zone_n,finite(r.observed_fraction)?fmt(100*r.observed_fraction,1)+"%":"—"])tr.append(make("td",v));table.append(tr);}
 if(map&&layers){layers.clearLayers();const bounds=[];for(const r of rows){const s=report.stations[r.station],ll=[s.lat,s.lon];bounds.push(ll);
  const color=finite(r[key])?"#267065":"#9aa5a0";
  L.circle(ll,{radius,color,fillOpacity:.12,weight:1}).addTo(layers);
  const tooltip=make("div",s.name+" · "+r.station+" | "+fmt(r.value)+" "+o.unit+" | "+key.toUpperCase()+" "+fmt(r[key]));
  L.circleMarker(ll,{radius:7,color,fillOpacity:.9}).bindTooltip(tooltip).addTo(layers);
 }if(bounds.length)map.fitBounds(bounds,{padding:[30,30],maxZoom:13});}
 const models=report.models.filter(x=>x.outcome===o.id&&x.media===m&&x.radius_m===radius);
 const results=[];
 for(const v of models){const split=v.split==="time"?"Newest year":"Spatial blocks",label=v.comparison==="cdr_increment"?"CDR "+(v.reference==="baseline"?"1990–2013":v.reference?.replace("ref_","").replace("_","–")||"reference"):"Spectral";
  if(v.status==="held_out_evaluation"){for(const [name,e] of Object.entries(v.models))results.push([split,label,name,v.train_rows,v.test_rows,fmt(e.mae),fmt(e.rmse),"Evaluated"]);}
  else results.push([split,label,"—",v.train_rows??0,v.test_rows??0,"—","—",v.status.replaceAll("_"," ")]);
 }
 fillTable($("v-models"),["Split","Comparison","Model","Train","Test","MAE","RMSE","Status"],results);
}
function updateMedia(){const o=$("v-outcome").value;options($("v-media"),[...new Set(report.rows.filter(r=>r.outcome===o).map(r=>r.media))].sort().map(x=>[x,x]));updateQuarter();}
function updateQuarter(){const o=$("v-outcome").value,m=$("v-media").value;options($("v-quarter"),[...new Set(report.rows.filter(r=>r.outcome===o&&r.media===m).map(r=>r.quarter))].sort().reverse().map(x=>[x,x]));render();}
async function start(){
 try{const res=await fetch("data/validation/clear-creek/report.json");if(!res.ok)throw Error("Report unavailable");report=await res.json();
 if(!report.rows.length){$("validation-status").textContent="Waiting for overlapping archived field and satellite data.";return;}
 $("validation-content").hidden=false;
 $("validation-status").textContent="Source-matched archive: "+report.rows.length+" station-quarter-parameter-radius rows (includes radius sensitivity duplicates).";
 options($("v-outcome"),report.outcomes.filter(o=>report.rows.some(r=>r.outcome===o.id)).map(o=>[o.id,o.name+" ("+o.unit+")"]));
 options($("v-radius"),report.config.radii_m.map(x=>[String(x),x+" m"]));
 if(window.L){map=L.map("validation-map").setView([29.57,-95.2],10);L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png",{attribution:"© OpenStreetMap contributors",maxZoom:18}).addTo(map);layers=L.layerGroup().addTo(map);}
 else $("validation-map").textContent="Map unavailable; station values remain accessible below.";
 $("v-screening").textContent=Object.entries(report.screening).map(([k,v])=>k.replaceAll("_"," ")+": "+v).join(" · ")+".";
 $("v-outcome").onchange=updateMedia;$("v-media").onchange=updateQuarter;for(const id of ["v-quarter","v-radius","v-index"])$(id).onchange=render;
 updateMedia();
 }catch(e){$("validation-status").textContent="The matching report is unavailable. It is generated automatically with Pages from the archived source files.";}
}
if(typeof document!=="undefined")start();
if(typeof module!=="undefined")module.exports={rho,rank};
