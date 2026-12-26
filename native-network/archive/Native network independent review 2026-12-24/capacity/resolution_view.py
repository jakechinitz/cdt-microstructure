"""Write an offline interactive viewer from the reference CSV. No server needed."""
from pathlib import Path
from collections import defaultdict
import json,csv
base=Path(__file__).parent
curves=defaultdict(list)
with (base/'resolution_traces.csv').open() as f:
    for row in list(csv.reader(f))[1:]:curves[row[0]].append([float(x) for x in row[1:]])
assert len(curves)==6 and all(len(v)==161 for v in curves.values())
template="""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Formation of the ten-cell seed</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f3f4ee;color:#193133;font:16px/1.5 system-ui,sans-serif}main{max-width:1130px;margin:auto;padding:32px 4%}
header{border-top:3px solid #165751;padding-top:18px}small{font-weight:650;color:#336563;letter-spacing:.12em}h1{font-family:Georgia,serif;font-weight:500;font-size:clamp(30px,5vw,48px);letter-spacing:-.035em;margin:10px 0;line-height:1.14}
p{max-width:80ch;margin:12px 0}.card{background:white;border:1px solid #d6dfd8;border-radius:14px;padding:20px;margin:24px 0}
.controls{display:flex;gap:15px;align-items:center;flex-wrap:wrap;justify-content:space-between}
button,select{font:inherit;color:#203c3d;background:#fff;border:1px solid #b4c7c7;border-radius:7px;padding:6px 10px;cursor:pointer}button:hover{background:#eef6f0}
svg{display:block;width:100%;overflow:visible;touch-action:pan-y;cursor:crosshair}input{width:100%;accent-color:#147269;margin:10px 0}
.grid{display:grid;grid-template-columns:minmax(0,2fr) minmax(275px,1fr);gap:24px;margin-top:16px}
.row{display:flex;padding:10px 0;border-top:1px solid #e2e7e4;align-items:center;font-size:14px;gap:6px}.row span{flex:1}
.row strong{font-variant-numeric:tabular-nums}.row input{width:16px;margin:0}#time{font-weight:700;font-variant-numeric:tabular-nums}
footer{font-size:14px;color:#445e5e}.hint{font-size:14px;color:#415e59}
@media(max-width:850px){.grid{grid-template-columns:1fr}main{padding:18px 3%}.card{padding:12px}.controls{gap:8px}select{width:100%}}
</style>
<main><header><small>CAPACITY RESEARCH &nbsp; / &nbsp; TEN INPUTS · TWENTY BONDS</small>
<h1>When does the seed close?</h1>
<p>Six reversible models start with the same ten unconnected units. Follow the probability of reaching the complete seed as the formation pulse runs.</p></header>
<section class="card">
<div class="controls"><select id="metric" aria-label="Observable"><option value="1">Complete seed probability</option><option value="2">Empty state probability</option><option value="3">Mean number of bonds</option><option value="4">Mean incomplete cells</option><option value="5">Weight outside the 21-level model</option></select>
<button id="peak">Return to π/2</button><span id="time"></span></div>
<div class="grid"><div><svg id="plot" viewBox="0 0 580 350" role="img" aria-label="Model comparison across pulse durations"></svg>
<input id="slider" type="range" min="0" max="160" value="80" aria-label="Dimensionless time"><div class="hint">Move the slider or click the chart. Time is measured in units of 1/g.</div></div>
<div id="legend"></div></div><p class="hint" id="about"></p></section>
<p><b>How to read the comparison</b></p>
<p>The square-root model assigns an equal scale to each remaining bond. The fixed budget model keeps the total outgoing strength at its initial value. Both give identical relative choices for the next addition. The reversible entropy model allows both additions and removals when maximizing the entropy rate at the same stationary weights.</p>
<p>The last three models keep the square-root transition entries and change the energy of the partial web. Costs are in units of g. A cell with one to three bonds counts as incomplete.</p>
<footer>All curves come from 4,756 symmetry classes, with 161 samples each. The complete seed is the sole permitted full geometry up to relabeling. This tests assembly inside that sector. Continued expansion, a stable end to the pulse and a physical time calibration remain open.</footer></main>
<script>
const data=DATAHERE;
const keys=Object.keys(data), labels=['Square root','Fixed budget','Reversible entropy','0.5 per bond','0.5 per incomplete cell','1 per incomplete cell'], colors=['#006b63','#b43f11','#8035aa','#2267aa','#917413','#b42d6b'];
const $=s=>document.getElementById(s), enabled=keys.map(()=>true);
$('legend').innerHTML=keys.map((k,i)=>'<label class="row"><input type="checkbox" checked style="accent-color:'+colors[i]+'" id="cb'+i+'"><span style="color:'+colors[i]+'">'+labels[i]+'</span><strong id="out'+i+'"></strong></label>').join('');
function draw(){
 const t=+$('slider').value,m=+$('metric').value,M=m===3?20:m===4?10:1;
 const x=i=>48+510*i/160,y=v=>308-282*v/M;
 const val=v=>M===1?(v>=1e-7&&v<.001?(100*v).toPrecision(3):(100*v).toFixed(2))+'%':v.toFixed(3);
 const text=(x,y,z,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'" fill="#486264" font-size="13">'+z+'</text>';
 const line=(x,y,u,v,c)=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'"/>';
 let s='';
 for(let i=0;i<=4;i++)s+=line(48,y(i*M/4),558,y(i*M/4),'#d7e1df')+text(42,y(i*M/4)+4,M===1?i*25+'%':i*M/4,'end')+text(x(i*40),334,['0','π/4','π/2','3π/4','π'][i]);
 s+=line(x(t),16,x(t),310,'#6a8281');
 keys.forEach((k,i)=>{
  const v=data[k][t][m];$('out'+i).textContent=val(v);
  if(enabled[i])s+='<polyline points="'+data[k].map((r,j)=>x(j)+','+y(r[m])).join(' ')+'" stroke="'+colors[i]+'" fill="none" stroke-width="2.5"/><circle r="4.5" fill="'+colors[i]+'" cx="'+x(t)+'" cy="'+y(v)+'"/>';
 });
 $('plot').innerHTML=s;$('time').textContent='gt = '+data[keys[0]][t][0].toFixed(4);
 $('about').textContent=m===5?'The 21-level model retains one coherent combination for each bond count. Other arrangements can carry amplitude at the same count.':'The reference pulse ends at π/2. Continuing the same dynamics can undo the assembly.';
}
keys.forEach((k,i)=>$('cb'+i).onchange=e=>{enabled[i]=e.target.checked;draw()});
$('slider').oninput=draw;$('metric').onchange=draw;$('peak').onclick=()=>{$('slider').value=80;draw()};
$('plot').onclick=e=>{const b=$('plot').getBoundingClientRect();$('slider').value=Math.round(((e.clientX-b.left)*580/b.width-48)*160/510);draw()};
draw();
</script></html>"""
with (base/'resolution_view.html').open('x',encoding='utf8') as f:
    f.write(template.replace('DATAHERE',json.dumps(curves,separators=(',',':'))))
