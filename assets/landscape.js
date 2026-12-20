"use strict";
const base="data/landscape/clear-creek/";
const colors={11:"#466f9d",12:"#c8e3eb",21:"#e4b9af",22:"#d97565",23:"#b54443",24:"#842e37",31:"#b5aca2",41:"#79a777",42:"#2b6746",43:"#4e875e",52:"#bdad78",71:"#d8cf86",81:"#e6dd68",82:"#b49c43",90:"#638b8d",95:"#9cbdb6"};
const el=id=>document.getElementById(id), show=(id,value)=>{el(id).textContent=value}, fmt=v=>Number.isFinite(v)?v.toFixed(4):"—";
async function json(url){const r=await fetch(url);if(!r.ok)throw Error("Data unavailable");return r.json()}
function options(id,items){const s=el(id);s.replaceChildren();for(const [v,name] of items){const o=document.createElement("option");o.value=v;o.textContent=name;s.append(o)}s.disabled=!items.length;}
function table(id,rows){const t=el(id);t.replaceChildren();for(const row of rows){const tr=document.createElement("tr");for(const v of row){const td=document.createElement("td");td.textContent=v??"—";tr.append(td)}t.append(tr)}}
function link(id,file){const a=el(id);a.hidden=!file;if(file)a.href=base+file;else a.removeAttribute("href")}
function popup(lines){const div=document.createElement("div");div.textContent=lines.join(" · ");return div}
function signed(v){if(!Number.isFinite(v))return "#aaa";if(v===0)return "#bbb";const c=v>0?[41,100,160]:[204,103,37], f=Math.min(1,Math.abs(v)/.25);return "rgb("+c.map(x=>Math.round(235+(x-235)*f)).join(",")+")"}
async function main(){
 const [d,boundary]=await Promise.all([json(base+"report.json"),json("data/watersheds/clear-creek/boundary.geojson")]);
 const maps=["land-map-a","land-map-b","event-map"].map(id=>{const m=L.map(id,{scrollWheelZoom:false});L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png",{attribution:"© OpenStreetMap contributors",maxZoom:18}).addTo(m);const border=L.geoJSON(boundary,{style:{color:"#173b38",weight:2,fill:false}}).addTo(m);m.fitBounds(border.getBounds());return m});
 let moving=false;for(let i=0;i<2;i++)maps[i].on("moveend",()=>{if(moving)return;moving=true;maps[1-i].setView(maps[i].getCenter(),maps[i].getZoom(),{animate:false});moving=false});
 const layers=[null,null,null], versions=[0,0,0];
 async function layer(i,file,styler,describe){const token=++versions[i];if(layers[i]){maps[i].removeLayer(layers[i]);layers[i]=null}if(!file)return;const g=await json(base+file);if(token!==versions[i])return;layers[i]=L.geoJSON(g,{style:f=>({weight:.3,color:"#555",fillColor:styler(f.properties),fillOpacity:.82}),onEachFeature:(f,l)=>l.bindPopup(popup(describe(f.properties)))}).addTo(maps[i])}
 const years=d.years, lc=d.land_cover, classes=lc.classes;
 show("land-status",years.length+" / "+(lc.last_year-lc.first_year+1)+" pinned-release years collected ("+lc.first_year+"–"+lc.last_year+"). Desired endpoint "+lc.desired_last_year+" requires a verified, consistent newer release. "+(!years.length?"No numerical land-cover maps yet.":""));
 for(const [code,name] of Object.entries(classes)){const s=document.createElement("span"),i=document.createElement("i");i.style.background=colors[code];s.append(i,document.createTextNode(name));el("land-legend").append(s)}
 options("land-a",years.map(y=>[y.year,y.year]));options("land-b",years.map(y=>[y.year,y.year]));if(years.length)el("land-b").value=years.at(-1).year;
 function annual(){const a=years.find(y=>y.year===+el("land-a").value),b=years.find(y=>y.year===+el("land-b").value);
  [a,b].forEach((y,i)=>{const suffix=i?"b":"a";show("land-"+suffix+"-title",y?"Year "+y.year:"Not collected");link("land-"+suffix+"-download",y?.map);layer(i,y?.map,p=>colors[p.code]||"#aaa",p=>[classes[p.code]||"Tied classes","n="+p.n,"dominant "+(100*p.dominant_fraction).toFixed(0)+"%"]).catch(()=>show("land-status","Map file could not load."))});
  const cell=(y,k)=>y&&y.valid?y.counts[k]+" ("+(100*y.counts[k]/y.valid).toFixed(1)+"%)":"—";
  table("land-counts",Object.entries(classes).map(([k,n])=>[n,cell(a,k),cell(b,k)]));const t=a&&b&&d.transitions.find(x=>x.from===Math.min(a.year,b.year)&&x.to===Math.max(a.year,b.year));show("land-transitions",t?t.from+" → "+t.to+": "+t.changed+" changed class of "+t.n+" matched centers. Not necessarily permanent conversion.":"Matched transition statistics are available for consecutive archived years (which may have a gap).")}
 el("land-a").onchange=annual;el("land-b").onchange=annual;annual();
 options("event-select",d.events.map(e=>[e.id,e.title]));
 function event(){const e=d.events.find(x=>x.id===el("event-select").value);if(!e)return;el("event-source").href=e.source;link("event-download",e.map);const metrics=[...new Set(e.rows.map(x=>x.metric))];const selected=el("event-metric").value;options("event-metric",metrics.map(k=>[k,k]));if(metrics.includes(selected))el("event-metric").value=selected;
  show("event-status",e.scope+". "+e.periods.join(" / ")+". "+e.available.length+" of 3 sampled. "+e.status.replaceAll("_"," ")+".");
  eventMetric()}
 function eventMetric(){const e=d.events.find(x=>x.id===el("event-select").value);if(!e)return;const k=el("event-metric").value,change=el("event-change").value;table("event-rows",e.rows.filter(x=>x.metric===k).map(x=>[x.group,x.metric,x.n,fmt(x.pre),fmt(x.event),fmt(x.post),fmt(x.event_minus_pre),fmt(x.post_minus_event)]));layer(2,e.map,p=>signed(p[k]?.[change]),p=>[k,change,fmt(p[k]?.[change]),"n="+(p[k]?.n??0)]).catch(()=>show("event-status","Event map unavailable."))}
 el("event-select").onchange=event;el("event-metric").onchange=eventMetric;el("event-change").onchange=eventMetric;event();
 options("strata-quarter",[...new Set(d.vegetation.map(x=>x.quarter))].map(x=>[x,x]));options("strata-reference",[...new Set(d.vegetation.map(x=>x.reference))].map(x=>[x,x]));
 function strata(){const rows=d.vegetation.filter(x=>x.quarter===el("strata-quarter").value&&x.reference===el("strata-reference").value&&x.support===el("strata-support").value);table("strata-rows",rows.map(x=>[x.group,x.class_year,x.n,fmt(x.mean)]));show("strata-status",rows.length?"Eligibility and sample counts by previous-year class.":"Awaiting completed baseline, target quarter and preceding-year land cover on the same grid.")}
 for(const id of ["strata-quarter","strata-reference","strata-support"])el(id).onchange=strata;strata();
}
main().catch(()=>{show("land-status","Research report or boundary could not load. No estimates displayed.");show("event-status","Research report unavailable.");show("strata-status","Research report unavailable.")});
