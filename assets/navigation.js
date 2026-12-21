"use strict";
(() => {
 const pages=[
 ["index","Home","BayouWatch Houston Clear Creek watershed research landscape disturbance ecological memory"],["explorer","Geographic explorer","map stations gauges flowlines NDVI NBR CDR land cover events"],
 ["rainfall","Rainfall","precipitation climate history"],["water-quality","Water quality","TCEQ EPA samples stations bacteria dissolved oxygen"],["analysis","Hydrology & analysis","USGS discharge gage height rainfall"],
 ["satellite","Satellite","Landsat NDVI NBR spectral vegetation"],["cdr-map","CDR map","resistance reference spatial comparison"],["landscape","Landscape","NLCD land use hurricane drought event"],
 ["comparative","Comparative ecosystem research","BayouWatch Amazon Texas Houston CDR benchmarking ecological memory transfer"],["research","Research laboratory","Amazon transferability scientific research interactive CDR time series experiment export"],["validation","Validation","independent evidence water quality"],["reference","Baseline studies","1990 2013 reference windows sensitivity"],["experiments","Experiments","disturbance memory prediction"],["methods","Methods","equations reproducibility"],["catalogue","Archive dashboard & data catalogue","download CSV GeoJSON archives citations availability"],["references","Sources & references","bibliography USGS NASA EPA Open Meteo H-GAC"]];
 const groups=[...document.querySelectorAll(".portal-nav details")];
 groups.forEach(g=>g.addEventListener("toggle",()=>{if(g.open){groups.filter(x=>x!==g).forEach(x=>x.open=false);if(g.classList.contains("site-search"))g.querySelector("input")?.focus();}}));
 document.addEventListener("click",e=>{if(!e.target.closest(".portal-nav"))groups.forEach(g=>g.open=false);});
 document.addEventListener("keydown",e=>{if(e.key==="Escape"){const g=groups.find(x=>x.open);if(g){g.open=false;g.querySelector("summary").focus();}}});
 const input=document.getElementById("site-query"),results=document.getElementById("search-results");
 if(!input||!results)return;
 function render(){const words=input.value.trim().toLowerCase().split(/\s+/).filter(Boolean),hits=pages.filter(p=>words.every(w=>p.join(" ").toLowerCase().includes(w)));results.replaceChildren();for(const [path,title] of hits){const a=document.createElement("a");a.href=path+".html";a.textContent=title;results.append(a);}if(!hits.length)results.textContent="No matching pages.";}
 input.addEventListener("input",render);render();
})();
