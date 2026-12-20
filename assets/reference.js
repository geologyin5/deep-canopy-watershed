"use strict";
const el=id=>document.getElementById(id);
const fmt=(v,n=4)=>Number.isFinite(v)?v.toFixed(n):"—";
const elem=(tag,text)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=text;return n;};
let data;
function opts(node,items){const before=node.value;node.replaceChildren(...items.map(([key,label])=>{const o=elem("option",label);o.value=key;return o;}));if(items.some(([k])=>k===before))node.value=before;}
function plot(rows){
 const box=el("ref-plot");box.replaceChildren();const available=rows.filter(r=>Number.isFinite(r.mean));
 if(!available.length){box.append(elem("p","No resistance estimates to display yet."));return;}
 const svg=(tag,attrs,text)=>{const n=document.createElementNS("http://www.w3.org/2000/svg",tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(text!==undefined)n.textContent=text;return n;};
 const chart=svg("svg",{viewBox:"0 0 640 210",role:"img","aria-label":"Mean CDR on full zero to one scale for selected support"});
 for(let i=0;i<=4;i++){let x=125+i*115;chart.append(svg("line",{x1:x,x2:x,y1:12,y2:176,stroke:"#dce6df"}),svg("text",{x,y:198,"text-anchor":"middle"},(i/4).toFixed(2)));}
 rows.forEach((r,i)=>{const y=17+i*40;chart.append(svg("text",{x:5,y:y+17},r.label));if(Number.isFinite(r.mean))chart.append(svg("rect",{x:125,y,width:460*r.mean,height:23,fill:"#28766a"}),svg("text",{x:Math.min(125+460*r.mean+4,590),y:y+17},fmt(r.mean,3)));else chart.append(svg("text",{x:132,y:y+17},"Unavailable"));});
 box.append(chart);
}
function cards(){
 const q=el("ref-season").value,container=el("ref-cards");container.replaceChildren();
 for(const w of data.config.windows){const r=data.readiness[q]?.[w.id];const c=elem("article");c.append(elem("h3",w.start+"–"+w.end),elem("strong",r?r.resolved+"/"+r.total:"—"),elem("p","Years resolved · "+w.min_obs+" valid years required per center"));if(r){const p=elem("progress");p.max=r.total;p.value=r.resolved;p.setAttribute("aria-label","Archive completeness");c.append(p,elem("p",r.status.replaceAll("_"," ")+" · "+r.sampled+" sampled years"));if(r.eligible_centers!==null)c.append(elem("p",r.eligible_centers.toLocaleString()+" eligible baseline centers"));}container.append(c);}
}
function render(){
 const q=el("ref-quarter").value,z=el("ref-zone").value,support=el("ref-support").value;
 const rows=data.config.windows.map(w=>({label:w.start+"–"+w.end,...(data.rows.find(r=>r.quarter===q&&r.zone===z&&r.support===support&&r.reference===w.id)||{status:"unavailable",mean:null,n:0})}));
 const body=el("ref-table");body.replaceChildren();
 for(const r of rows){const tr=elem("tr");for(const v of [r.label,r.n,fmt(r.mean),Number.isFinite(r.saturation_fraction)?fmt(r.saturation_fraction*100,2)+"%":"—",fmt(r.mean_delta),fmt(r.mean_abs_delta),r.status.replaceAll("_"," ")])tr.append(elem("td",String(v)));body.append(tr);}
 el("ref-message").textContent=support==="individual"?"Individual support can differ between windows. Use common support for fair comparison.":rows.every(r=>r.status==="ready")?"All reported windows use the same eligible target centers. Compare differences and coverage, not just the highest resistance.":"Common-support estimates unavailable until all four reference windows are resolved and share eligible locations.";
 plot(rows);
}
(async()=>{try{
 const r=await fetch("data/reference/clear-creek/report.json");if(!r.ok)throw Error("Report unavailable");data=await r.json();el("ref-content").hidden=false;
 el("ref-status").textContent=data.rows.length?"Reference report built from archived data. Missing estimates are withheld.":"Awaiting archived satellite observations.";
 el("ref-source").href=data.config.source;
 opts(el("ref-quarter"),[...new Set(data.rows.map(r=>r.quarter))].sort().reverse().map(q=>[q,q]));
 opts(el("ref-zone"),[...new Set(data.rows.map(r=>r.zone))].map(z=>[z,z.replaceAll("_"," ")]));
 if(el("ref-quarter").value)el("ref-season").value=el("ref-quarter").value.slice(-1);
 el("ref-season").onchange=cards;el("ref-quarter").onchange=()=>{el("ref-season").value=el("ref-quarter").value.slice(-1);cards();render();};
 el("ref-zone").onchange=el("ref-support").onchange=render;cards();render();
 }catch(e){el("ref-status").textContent="Reference study unavailable. The report is generated automatically from the satellite archive on publication.";}})();
