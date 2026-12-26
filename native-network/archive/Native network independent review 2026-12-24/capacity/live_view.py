"""Offline probability comparison for the finite aperture tests."""
import json,csv
from pathlib import Path
from collections import defaultdict
P=defaultdict(list);S=defaultdict(list)
def make(r):
    l={'all_second':'All second cuts','strict':'Matched cuts','loose':'Relaxed topology'}[r['closure']]
    return l+' · '+('uncapped' if r['cap']=='50' else r['cap']+' free ports')+' · r='+r['recruit']
for name in ('live_all','live'):
    for key in ('scores','series'):
        with open(name+'_'+key+'.csv') as f:
            for r in csv.DictReader(f):
                a=[float(r[k]) for k in 'same swap larger smaller unfinished'.split()]
                assert abs(sum(a)-1)<1e-10
                if key=='scores':S[make(r)].append([*a,float(r['mean_closed_N'])])
                else:P[make(r)].append([float('%.9g'%max(0,v)) for v in a])
assert len(P)==13 and all(len(t)==2049 for t in P.values())
html="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Local formation • Paper Sim</title><style>
*{box-sizing:border-box}body{margin:0;font:16px/1.55 system-ui;background:#f2f4ef;color:#1d3942}main{max-width:1040px;margin:auto;padding:3vw}h1,h2{font-family:Georgia;font-weight:400;line-height:1.15}h1{font-size:clamp(34px,5vw,52px);margin:12px 0}p{max-width:78ch}small{color:#4b6669}article{background:white;padding:20px;border-radius:15px;margin:20px 0}select{font:inherit;background:white;border:1px solid #97aaa6;border-radius:6px;padding:7px;max-width:100%}svg,input{width:100%}input{accent-color:#14796d}#key{display:flex;gap:18px;flex-wrap:wrap}div{overflow:auto}table{border-collapse:collapse;font-size:14px;width:100%;white-space:nowrap;font-variant-numeric:tabular-nums}th,td{padding:9px;border-bottom:1px solid #e4e9e8;text-align:right}th:first-child,td:first-child{text-align:left}button{padding:7px;border:1px solid #bbc6c3;border-radius:6px;background:white;color:#18443f;font:inherit}
</style><main><small>LOCAL FORMATION &nbsp; / &nbsp; 24 DEC 2026</small><h1>What can a free port do?</h1>
<p>The initial geometry has 20 cells. Every bond can open. A fixed working region allows new capacity to connect in any connected order. The curves show the whole probability, including unfinished changes.</p>
<select id="run" aria-label="Model and cap"></select>
<article><div id="key"></div><p><select id="show" aria-label="Outcomes"><option value="2">Larger and smaller</option><option value="5">All outcomes</option><option value="1">Rearranged only</option><option value="4">Unfinished only</option></select></p>
<svg id="plot" viewBox="0 0 950 320" role="img" aria-label="Raw outcome probabilities over dimensionless time"></svg><input type="range" id="time" min="0" max="2048" value="1024" aria-label="Dimensionless time">
<div id="table"></div>
<small>gt is dimensionless. The last column uses completed outcomes only. Each window divides the integrated complete cell count by integrated completion probability.</small></article>
<h2>Reading the controls</h2><p>All second cuts includes every connected two-cut state of the opening web. Matched cuts omits 342 of these. Relaxed topology also admits seven closures with extra holes. A cap limits the number of vacant ports on active cells. Uncapped leaves the size and working-region restrictions in place. The parameter r multiplies the rate for first attachment and its reverse.</p>
<p>Read LIVE_PORTS.md for the geometric exception, numerical tests and assumptions. Each sample represents a possible measurement on an otherwise unmeasured evolution.</p></main>
<script>
const [P,S]=DATA,$=s=>document.getElementById(s),run=$('run'),time=$('time'),show=$('show'),palette=['#4b6194','#815ba5','#007966','#bd4723','#657571'],labels=['Same','Rearranged','Larger','Smaller','Unfinished'];
for(const k of Object.keys(P))run.add(new Option(k,k));run.value='All second cuts · uncapped · r=1';
function draw(){
let k=run.value,A=P[k],t=+time.value,choice=+show.value,L=choice===5?[0,1,2,3,4]:choice===2?[2,3]:[choice],mx=Math.max(1e-10,...L.map(i=>Math.max(...A.map(r=>r[i])))),X=i=>98+830*i/2048,Y=y=>274-252*y/mx;
$('key').innerHTML=L.map(i=>'<strong style="color:'+palette[i]+'">'+labels[i]+'</strong>').join('');
let svg='';for(let j=0;j<5;j++){let v=j*mx/4;svg+='<text x="90" text-anchor="end" y="'+(Y(v)+5)+'">'+Number((100*v).toPrecision(3))+'%</text><path stroke="#e0e9ea" d="M98 '+Y(v)+'H928"/><text x="'+X(512*j)+'" y="307" text-anchor="middle">'+(j?j+'π':'0')+'</text>'}
for(const i of L)svg+='<polyline fill="none" stroke="'+palette[i]+'" stroke-width="2" points="'+A.map((a,j)=>X(j)+','+Y(a[i])).join(' ')+'"/>';
$('plot').innerHTML=svg+'<path d="M'+X(t)+' 18V276" stroke="#123843"/>';
let s='<table><tr><th>Window</th>'+labels.map(n=>'<th>'+n+'</th>').join('')+'<th>N if closed</th></tr>',r=A[t],c=r.slice(0,4).reduce((a,b)=>a+b,0);
[[...r,20+10*(r[2]-r[3])/c],...S[k]].forEach((a,i)=>s+='<tr><td>'+['gt = '+(t/512).toFixed(3)+'π','0 to 2π','2π to 4π'][i]+'</td>'+a.map((x,j)=>'<td>'+(j===5?x.toFixed(6):x>0&&x<.000001?(x*100).toExponential(2)+'%':(100*Math.max(0,x)).toFixed(5)+'%')+'</td>').join('')+'</tr>');
$('table').innerHTML=s+'</table>'}
for(let e of [run,time,show])e.oninput=draw;draw()
</script></html>"""
Path('live_view.html').open('x',encoding='utf8').write(html.replace('DATA',json.dumps([P,S],separators=(',',':'))))
