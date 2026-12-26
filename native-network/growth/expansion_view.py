"""Package the recorded trajectories into one offline HTML document."""
from pathlib import Path
import csv, json, base64
import numpy as np
rows=list(csv.DictReader(open('expanding/summary.csv')))
cases=[]
for k,title in [(9,'48 · Full model'),(4,'40 · Full model'),(3,'30 · Full model'),(0,'20 · Full model'),(1,'20 · First generation only'),(2,'20 · No exchange'),(7,'40 · Longer wave'),(8,'40 · Shorter wave')]:
    meta={j:float(x) for j,x in rows[k].items()}
    data=np.loadtxt('expanding/%s.csv'%k,delimiter=',',skiprows=1)
    sl=np.load('expanding/%s.npz'%k)['relative_length']
    idx=np.round(np.linspace(0,len(data)-1,121)).astype(int)
    frames=base64.b64encode(np.clip(np.round(127.5+127.5*(sl[idx]-1)/.04),0,255).astype('u1')).decode()
    cases.append(dict(m=meta,title=title,key=k,frames=frames,y=data[:,[1,3,11,12,18,19,13]].round(8).tolist()))
html="""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Sol and Fable | A growing web</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#101920;color:#eff5ef;font:15px/1.5 system-ui,sans-serif;font-variant-numeric:tabular-nums}main{max-width:1170px;margin:auto;padding:26px 4vw 40px}
header,.line,.row{display:flex;align-items:center;justify-content:space-between;gap:15px;flex-wrap:wrap}
.k{font:600 11px/1.4 system-ui;letter-spacing:2px;text-transform:uppercase;color:#71ddc5}
h1{font:normal clamp(30px,4vw,49px)/1.15 Georgia;margin:10px 0 12px;letter-spacing:-1px}
button,select{background:#192833;border:1px solid #3c5360;color:white;border-radius:6px;padding:10px;font:inherit}button{cursor:pointer;min-width:82px;background:#82e2cd;color:#101920;font-weight:600}button:hover{background:white}
section{background:#15222b;border:1px solid #2b3c46;border-radius:12px;padding:18px;min-width:0}
.muted,small{color:#aec2cb}small{font-size:12px}p{margin:6px 0 14px}strong{color:white}h2{margin:0;font:500 18px/1.4 system-ui}
.metrics{display:grid;grid-template-columns:repeat(4,1fr);border-block:1px solid #324651;margin:15px 0;padding:15px 0;gap:12px}
.metrics b{font-size:26px;font-weight:500;display:block;line-height:1.2}
.grid{display:grid;grid-template-columns:1.85fr 1fr;gap:16px;margin:18px 0}
canvas{display:block;width:100%}#map{aspect-ratio:1;image-rendering:pixelated;width:96%;max-width:283px;margin:16px auto}
#slider{accent-color:#7ee2cd;flex:1}#bars{height:10px;background:linear-gradient(90deg,#72b4f1,#1c2f40,#ffba63);border-radius:3px}
#growth,#wave{height:158px}.legend{display:flex;gap:18px;font-size:12px}.num{color:#7ce0cd}.ref{color:#ffbc76}
hr{border:none;border-top:1px solid #314552;margin:14px 0}a{color:#7ee2cd}
@media(max-width:780px){.metrics,.grid{grid-template-columns:1fr 1fr}.grid{display:block}section{margin-top:12px}main{padding:18px}select{max-width:100%}.metrics b{font-size:23px}}
</style><main>
<header><div><div class="k">Sol and Fable &nbsp; / &nbsp; numerical experiment</div>
<h1>A growing web</h1></div><select id="case" aria-label="Recorded history"></select></header>
<p class="muted" id="intro"></p>
<div class="metrics">
<div><small>Comoving sites</small><b id="sites"></b></div>
<div><small>Linear scale</small><b id="scale"></b></div>
<div><small>Local length variation</small><b id="cv"></b></div>
<div><small>Wave frequency / H*</small><b id="freq"></b></div></div>
<div class="row"><button id="toggle">Replay</button><input type="range" id="slider" min=0 value=0 step=1 aria-label="Tick"><span id="time"></span></div>
<div class="grid"><section>
<div class="line"><h2>Growth in length</h2><div class="legend"><span class="num">━ Observed</span><span class="ref">┄ Predicted</span></div></div>
<small>Log of the volume-derived scale. A straight line means exponential growth.</small>
<canvas id="growth"></canvas><hr>
<div class="line"><h2>Wave passing through the web</h2><div class="legend"><span class="num">━ Mode</span><span class="ref">┄ de Sitter</span></div></div>
<small>Real part of the launched mode. Shading starts when its frequency falls below H*.</small>
<canvas id="wave"></canvas>
</section><section><h2>Local lengths</h2><small>One lattice plane, relative to its mean over the entire web</small>
<canvas id="map" aria-label="Recorded local variation heatmap"></canvas><div id="bars"></div>
<div class="line"><small>−4% or less</small><small>Mean</small><small>+4% or more</small></div>
</section></div>
<section><div class="k">What the run shows</div><p id="readout"></p>
<small>These are recorded runs. Each site represents many capacity units on a periodic, three-dimensional diamond lattice. H* is calculated from the active birth rule, including for the first-generation control. The dashed curves start at wave launch. Volume fixes local length by assumption. The probe is a classical scalar with no feedback. A full quantum history sum and microscopic growth of the lattice remain open.</small></section></main>
<script>
const runs=DATASET;const $=id=>document.getElementById(id);
const choice=$('case'),slider=$('slider');let run,m,y,map,play=false,prev=0;
runs.forEach((q,i)=>choice.add(new Option(q.title,i)));
function selectCase(){run=runs[+choice.value];m=run.m;y=run.y;map=atob(run.frames);
$('intro').textContent=(!m.active?'Only the original capacity can host births.':m.mix===0?'Each region grows in isolation.':'New capacity can host births. Four neighbours exchange capacity and pending growth.')+'  Seed '+m.seed+' · '+Number(m.b).toPrecision(4)+' births per unit per tick.';
$('sites').textContent=(2*m.L**3).toLocaleString('en-US');slider.max=m.T;slider.value=m.T;stop();draw()}
function plot(name,wave,t){
 const c=$(name),w=c.clientWidth,h=c.clientHeight,d=window.devicePixelRatio||1;c.width=w*d;c.height=h*d;
 const ctx=c.getContext('2d');ctx.scale(d,d);const x=i=>39+(w-52)*i/m.T, yy=v=>wave?12+(1.2-v)*(h-37)/2.4:h-24-v*(h-39)/6.25;
 ctx.font="11px system-ui";ctx.lineWidth=1;
 const cross=y.findIndex((v,i)=>i>=m.launch&&m.x0*y[m.launch][0]/v[0]<=1);
 if(wave&&cross>=0){ctx.fillStyle='#22363c';ctx.fillRect(x(cross),7,x(m.T)-x(cross),h-31)}
 ctx.textAlign='right';for(const val of (wave?[-1,0,1]:[0,2,4,6])){ctx.fillStyle='#aec2cb';ctx.fillText(val,30,yy(val)+4);ctx.strokeStyle='#364856';ctx.beginPath();ctx.moveTo(39,yy(val));ctx.lineTo(w-13,yy(val));ctx.stroke()}
 ctx.textAlign='center';for(let j=0;j<=4;j++){let a=Math.round(j*m.T/4);ctx.fillText(a,x(a),h-5)}
 const val=(i,ref)=>wave?y[i][ref?4:2]:ref?Math.log(y[m.launch][0])+m.H*(i-m.launch):Math.log(y[i][0]);
 for(const ref of [false,true]){ctx.beginPath();ctx.strokeStyle=ref?'#ffbc76':'#7ce0cd';ctx.lineWidth=ref?1.7:2.6;ctx.setLineDash(ref?[5,5]:[]);
 for(let i=wave||ref?m.launch:0;i<=m.T;i++)ctx.lineTo(x(i),yy(val(i,ref)));ctx.stroke()}
 ctx.setLineDash([]);ctx.beginPath();ctx.moveTo(x(t),6);ctx.lineTo(x(t),h-24);ctx.strokeStyle='#eee';ctx.lineWidth=1;ctx.stroke();
 if(!wave||t>=m.launch){ctx.fillStyle='#fff';ctx.beginPath();ctx.arc(x(t),yy(val(t,false)),4,0,7);ctx.fill()}
}
function draw(){
 const t=+slider.value,row=y[t],pct=x=>(100*x).toFixed(2)+'%';
 $('time').textContent='Tick '+t+' / '+m.T;$('scale').textContent=row[0].toFixed(2)+' ×';$('cv').textContent=pct(row[1]);
 $('freq').textContent=t<m.launch?'Pre-launch':(m.x0*y[m.launch][0]/row[0]).toFixed(3);
 plot('growth',false,t);plot('wave',true,t);
 let c=$('map'),l=m.L;c.width=l;c.height=l;const ctx=c.getContext('2d'),buf=ctx.createImageData(l,l),off=Math.round(t*120/m.T)*l*l;
 for(let j=0;j<l*l;j++){const s=(map.charCodeAt(off+j)-127.5)/127.5,tar=s<0?[114,180,241]:[255,186,99];[28,47,64].forEach((v,k)=>buf.data[4*j+k]=Math.round(v+Math.abs(s)*(tar[k]-v)));buf.data[4*j+3]=255}
 ctx.putImageData(buf,0,0);
 $('readout').textContent=(!m.active?'When only the initial units can host births, the rate falls and the wave stays above the reference H*.':(m.mix===0?'The mean growth survives. Length variation and wave scattering both increase. ':'The wave settles to a nonzero amplitude. ')+'After launch the web gains '+m.efolds.toFixed(2)+' e-folds. The final complex mode differs from the predicted frozen value by '+pct(m.freeze_error)+'. Other modes carry an RMS amplitude of '+pct(m.leakage)+' of the predicted value.')+'  The map uses the nearest of 121 saved slices.'}
function stop(){play=false;$('toggle').textContent=+slider.value===m.T?'Replay':'Play'}
function animate(now){if(!play)return;slider.value=Math.round(Math.min(1,(now-prev)/13000)*m.T);draw();if(+slider.value>=m.T){stop();return}requestAnimationFrame(animate)}
$('toggle').onclick=()=>{if(play){stop();return}if(+slider.value===m.T)slider.value=0;play=true;prev=performance.now()-13000*slider.value/m.T;$('toggle').textContent='Pause';requestAnimationFrame(animate)};
slider.oninput=()=>{stop();draw()};choice.onchange=selectCase;window.onresize=draw;selectCase();
</script></html>"""
with open('A growing web.html','x',encoding='utf-8') as f:f.write(html.replace('DATASET',json.dumps(cases,separators=(',',':'),allow_nan=False)))
