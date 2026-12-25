"""Make the self-contained offline viewer. The simulation tables are the numerical source."""
import csv,json
from pathlib import Path
from collections import defaultdict
T=defaultdict(list);S=defaultdict(dict);B=defaultdict(list)
def key(r):return r['rule']+' / '+r['graph']
def read(name):
    with open(name+'.csv') as f:yield from csv.DictReader(f)
for row in read('competition_traces'):
    T[key(row)].append([round(max(0,float(row[x])),12) for x in 'same other20 up30 up40 down10 unfinished'.split()])
for row in read('competition_scores'):
    S[key(row)][row['sample']]=[float(row[x]) for x in 'same other20 up30 up40 down10 unfinished closed_delta_N'.split()]
for row in read('bond_series'):
    B[key(row)].append(round(float(row['all_excess_bonds']),7))
assert len(T)==17 and all(len(x)==1025 for x in T.values())
for k in list(B):
    if len(B[k])==2049:B[k]=B[k][::2]
    assert len(B[k])==1025
page="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Four outcomes | Native web</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f3f3ef;color:#173345;font:16px/1.5 system-ui,sans-serif}main{max-width:1040px;margin:auto;padding:3vw}h1{font:500 clamp(30px,5vw,51px)/1.1 Georgia;margin:14px 0}h2{font:500 23px Georgia}p,small{max-width:78ch;color:#4b6170}article{background:white;margin:22px 0;padding:20px;border-radius:14px}select{font:inherit;border:1px solid #a2b0bd;border-radius:7px;background:white;padding:9px;max-width:100%}label{margin-right:15px}svg{width:100%;display:block}input{width:100%;accent-color:#203f58}#legend{display:flex;gap:13px;flex-wrap:wrap;font-size:14px}#legend b{display:block;font-size:21px;font-variant-numeric:tabular-nums}#legend span{border-top:5px solid;padding:6px;flex:auto}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:14px}th,td{text-align:right;padding:9px 6px;white-space:nowrap;border-bottom:1px solid #eceeed}td:first-child,th:first-child{text-align:left}.wrap{overflow:auto}small{display:block}strong{color:#143a51}
</style><main><small>CAPACITY RESEARCH &nbsp; / &nbsp; 24 DEC 2026</small>
<h1>What becomes of twenty cells?</h1>
<p>The reference model favours larger completed webs. Counting the marked moves reverses the two-window result. Most of the reference state lies between finished webs.</p>
<label for="pick">Run</label><select id="pick"></select>
<article><div id="legend"></div>
<svg id="plot" viewBox="0 0 960 305" role="img" aria-label="Stacked probabilities for the five outcomes over time"></svg>
<input type="range" min="0" max="1024" value="128" id="time" aria-label="Dimensionless time">
<div id="readout"></div><small>Drag to inspect a single time. Each sample describes a separate possible readout. The evolving state is never measured between samples.</small></article>
<article><h2>What survives time averaging?</h2><div class="wrap"><table><thead><tr><th>Window</th><th>Same</th><th>Other 20</th><th>30</th><th>40</th><th>10</th><th>Unfinished</th><th>Mean N if closed</th></tr></thead><tbody id="scores"></tbody></table></div>
<p id="note"></p><small>The last column divides integrated cell count on completed webs by their integrated probability. The horizontal axis uses gt, with no conversion to proper time.</small></article>
<p>Core admits 174 web shapes. Outer opens one further layer to 6,377 shapes. Marked counts face placements and inverse channels. Match keeps the two swap neighbours, one smaller and one larger neighbour. Direct skips internal states. The five matched stars are isomorphic here.</p>
<p>See FOUR_WAY.md for definitions, accuracy tests and long-time results.</p></main>
<script>
const [T,S,B]=DATA,el=k=>document.getElementById(k),pick=el('pick'),time=el('time'),pct=x=>x>0&&x<.00005?'<0.005%':(100*Math.max(0,x)).toFixed(2)+'%';
for(const k of Object.keys(T))pick.add(new Option(k.replaceAll('_',' '),k));
const colors=['#30547c','#c19839','#038572','#c35540','#e4e8ed'],names=['Same or returned','Rearranged','Larger','Smaller','Unfinished'];
function five(r){return [r[0],r[1],r[2]+r[3],r[4],r[5]]}
function sample(){
let t=+time.value,k=pick.value,r=T[k][t],x=920*t/1024;
el('marker').setAttribute('x1',x);el('marker').setAttribute('x2',x);
el('legend').innerHTML=five(r).map((v,i)=>'<span style="border-color:'+colors[i]+'">'+names[i]+'<b>'+pct(v)+'</b></span>').join('');
el('readout').innerHTML='<strong>gt = '+(t/256).toFixed(3)+'π</strong> &nbsp; '+pct(1-r[5])+' completed'+(B[k]?' &nbsp; '+(40+B[k][t]).toFixed(2)+' bonds across the full state':'');
}
function redraw(){
let k=pick.value,A=T[k].map(five),y=A.map(()=>260),svg='';
for(let j=0;j<5;j++){
let points=y.map((v,i)=>[920*i/1024,v].join(','));
y=y.map((v,i)=>v-250*A[i][j]);
svg+='<polygon fill="'+colors[j]+'" points="'+points.concat(y.map((v,i)=>[920*i/1024,v].join(',')).reverse()).join(' ')+'"/>';
}
for(let j=0;j<5;j++)svg+='<text x="'+(j*230)+'" y="288" fill="#345" text-anchor="'+(j==0?'start':'middle')+'">'+(j?j+'π':'0')+'</text>';
el('plot').innerHTML=svg+'<line x1="460" x2="460" y1="10" y2="260" stroke="#5b6170" stroke-dasharray="4 4"/><line id="marker" y1="10" y2="260" stroke="#162734" stroke-width="2"/>';
el('scores').innerHTML=Object.entries(S[k]).map(([n,r],i)=>'<tr><td>'+['π/2','0 to 2π','2π to 4π'][i]+'</td>'+r.slice(0,6).map(x=>'<td>'+pct(x)+'</td>').join('')+'<td><b>'+(20+r[6]).toFixed(3)+'</b></td></tr>').join('');
el('note').textContent=B[k]?'Bond counts include every unfinished change. The starting web has 40 bonds.':'This comparison reports completed sizes and total unfinished weight.';
sample()}
pick.onchange=redraw;time.oninput=sample;redraw();
</script></html>"""
with Path('four_view.html').open('x',encoding='utf8') as f:f.write(page.replace('DATA',json.dumps([T,S,B],separators=(',',':'))))
