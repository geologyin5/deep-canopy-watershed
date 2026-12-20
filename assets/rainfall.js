'use strict';
const $ = id => document.getElementById(id);
function csvRows(text) {
  const lines = text.trim().split(/\r?\n/);
  if (!lines.length || lines[0] !== 'date,precipitation_mm') throw new Error('Unexpected archive format');
  return lines.slice(1).map(line => {
    const [date,value] = line.split(',');
    if (!/^\d{4}-\d{2}-\d{2}$/.test(date) || !/^\d+(?:\.\d+)?$/.test(value)) return null;
    const mm=Number(value);
    return Number.isFinite(mm) && mm>=0 ? {date,mm} : null;
  }).filter(Boolean);
}
function draw(rows) {
  const years=[...new Set(rows.map(r=>r.date.slice(0,4)))].sort().reverse();
  const select=$('year'); select.innerHTML=years.map(y=>'<option value="'+y+'">'+y+'</option>').join('');select.disabled=false;
  $('count').textContent=rows.length.toLocaleString();$('earliest').textContent=rows[0].date;$('latest').textContent=rows[rows.length-1].date;
  function render(){
    const subset=rows.filter(r=>r.date.startsWith(select.value));
    const svg=$('chart');svg.innerHTML='';
    if(!subset.length){$('status').textContent='No observations for this year.';return;}
    $('status').textContent=subset.length+' available days in '+select.value+' · Missing days are not plotted.';
    const ns='http://www.w3.org/2000/svg', W=800,H=250,l=47,r=16,t=22,b=30, yMax=Math.max(1,...subset.map(d=>d.mm)), yScale=(H-t-b)/yMax;
    function node(tag,attributes){const el=document.createElementNS(ns,tag);Object.entries(attributes).forEach(([k,v])=>el.setAttribute(k,String(v)));svg.appendChild(el);return el}
    for(let i=0;i<=4;i++){const y=t+i*(H-t-b)/4;node('line',{x1:l,x2:W-r,y1:y,y2:y,stroke:'#d9e6dd'});const label=node('text',{x:3,y:y+4,fill:'#526f65','font-size':12});label.textContent=(yMax*(4-i)/4).toFixed(1)}
    const start=new Date(select.value+'-01-01T00:00:00Z').getTime(), end=new Date((Number(select.value)+1)+'-01-01T00:00:00Z').getTime();
    const width=(W-l-r), px=Math.max(1,width/( (end-start)/86400000 ));
    subset.forEach(d=>{const x=l+(new Date(d.date+'T00:00:00Z').getTime()-start)/(end-start)*width;node('rect',{x,y:t+(yMax-d.mm)*yScale,width:px,height:Math.max(d.mm*yScale,.35),fill:'#327f75'});});
    for(let month=0;month<12;month+=2){const dt=new Date(Date.UTC(Number(select.value),month,1));const x=l+(dt.getTime()-start)/(end-start)*width;const el=node('text',{x,y:H-8,fill:'#647b71','font-size':12});el.textContent=dt.toLocaleString('en-US',{month:'short',timeZone:'UTC'});}
  }
  select.addEventListener('change',render);render();
}
fetch('data/rainfall/daily.csv',{cache:'no-store'}).then(r=>{if(!r.ok)throw Error('Archive not published yet');return r.text()}).then(t=>{const rows=csvRows(t).sort((a,b)=>a.date.localeCompare(b.date));if(!rows.length)throw Error('No archived observations yet');draw(rows)}).catch(e=>{$('status').textContent=e.message+'. Run the archive collection workflow to publish observations.';$('visual').textContent='No verified rainfall observations available yet.';$('count').textContent='0';});
