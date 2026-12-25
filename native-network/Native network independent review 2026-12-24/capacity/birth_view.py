"""Create a standalone offline section viewer for the certified coordinates."""
from birth_certificate import getfit,frame,N,c
import json
from pathlib import Path
import numpy as np
Y=getfit()/N*frame
C=c.tolist()
for i,t in enumerate(C):t.append(10 if i>=960 else t[4]-91)
view="""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>A pocket opening in flat space</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f1f0ea;color:#17292d;font:16px/1.5 system-ui,sans-serif}
main{max-width:1020px;margin:auto;padding:32px 20px}header{display:flex;align-items:baseline;justify-content:space-between;gap:16px;flex-wrap:wrap}
h1{font:clamp(29px,4vw,45px)/1.15 Georgia,serif;margin:10px 0}header span,.tag{letter-spacing:.1em;text-transform:uppercase;font-size:11px;font-weight:700;color:#405e62}
p{max-width:800px;margin:8px 0 18px}section{background:#fffefb;border:1px solid #d1d3ca;border-radius:12px;overflow:hidden}
#view{display:block;width:100%;background:#e2e6e5}.controls{padding:16px 22px;display:grid;gap:16px}
label{display:grid;grid-template-columns:150px 1fr 76px;align-items:center;font-size:14px;gap:14px}
input{accent-color:#077a72;width:100%;margin:0}output{text-align:right;font-variant-numeric:tabular-nums}
#key{display:flex;align-items:center;gap:12px;flex-wrap:wrap;padding:12px 22px;border-bottom:1px solid #e9e6df;font-size:13px}
i{display:inline-block;width:12px;height:12px;border-radius:3px;background:var(--c);margin-right:5px;vertical-align:-1px}
.cards{display:grid;grid-template-columns:repeat(3,1fr);gap:10px;margin:14px 0}article{padding:15px;background:white;border-radius:8px}
strong{font-size:clamp(20px,3vw,28px);display:block;font-variant-numeric:tabular-nums}small{font-size:14px;color:#465555;display:block}
@media(max-width:600px){label{grid-template-columns:82px 1fr 54px;gap:10px;font-size:12px}article{padding:10px}.tag{font-size:9px}small{font-size:12px}main{padding:18px 10px}}
</style><main><header><h1>A pocket opening in flat space</h1><span>54 → 64 cells · metric trial</span></header>
<p>Two old cells give up part of their volume. Drag the time slider to follow the opening, then move the cut to see other parts of the ten new cells.</p>
<section><svg id="view" viewBox="0 0 960 435" aria-label="Section of the two moving faces, the filling, and the new cells"></svg>
<div id="key"><span><i style="--c:#ccd3d4"></i>Old neighbors</span><span><i style="--c:#e2af51"></i>Filling</span><span><i style="--c:#1b847a"></i>New A cells</span><span><i style="--c:#6479b8"></i>New B cells</span><span>Dashed line marks the original face</span></div>
<div class="controls"><label>Fraction of step<input id="tt" type="range" min="0" max="100" value="100"><output id="to"></output></label>
<label>Cut position<input id="yy" type="range" min="-78" max="78" value="9"><output id="yo"></output></label></div></section>
<div class="cards"><article><div class="tag">Pocket region</div><strong id="pv"></strong><small>Original cell volumes</small></article><article><div class="tag">Two neighbors</div><strong id="ov"></strong><small>Original cell volumes</small></article><article><div class="tag">Whole space</div><strong>54.000</strong><small>Original cell volumes</small></article></div>
<small>The drawing is a section through the computed four-dimensional mesh at fixed time and depth. The shaded background identifies the two sides, with their distant boundaries omitted. Values below the sliders measure the entire three-dimensional region including the filling. Intermediate cuts use the embedding time, which need not be the physical clock. The final cells are smaller than the original cages.</small></main>
<script>
const pts=__POINTS__,cells=__CELLS__;
const $=id=>document.getElementById(id), colors=['#1d635f','#168477','#4da28d','#7ebc9f','#24695e','#344b80','#627cb7','#7e92c0','#4c64ac','#9aa7d1','#e2af51'];
const names=['A0','A1','A2','A3','A4','B0','B1','B2','B3','B4','Filling'];
function slice(T,y){
 let polygons=[],area=0;
 for(let cell of cells){
   let p=cell.slice(0,5).map(i=>pts[i]), points=[];
   for(let i=0;i<3;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<5;k++){
      let a=p[i],b=p[j],d=p[k],u=b[1]-a[1],v=d[1]-a[1],w=b[3]-a[3],z=d[3]-a[3],den=u*z-v*w;
      if(Math.abs(den)<1e-13)continue;
      let r=((y-a[1])*z-v*(T-a[3]))/den,s=(u*(T-a[3])-w*(y-a[1]))/den;
      if(r< -1e-9||s< -1e-9||r+s>1.000000001)continue;
      let h=[0,2].map(l=>a[l]+r*(b[l]-a[l])+s*(d[l]-a[l]));
      if(!points.some(q=>Math.hypot(q[0]-h[0],q[1]-h[1])<1e-8))points.push(h)
   }
   if(points.length<3)continue;
   let avg=[0,1].map(k=>points.reduce((s,q)=>s+q[k],0)/points.length)
   points.sort((a,b)=>Math.atan2(a[1]-avg[1],a[0]-avg[0])-Math.atan2(b[1]-avg[1],b[0]-avg[0]))
   let size=0;points.forEach((q,i)=>{let r=points[(i+1)%points.length];size+=(q[0]*r[1]-q[1]*r[0])/2})
   if(size>1e-10){area+=size;polygons.push([cell[5],points])}
 }
 return {area,polygons}
}
function redraw(){
 const t=+$('tt').value/100,y=+$('yy').value/100,m=x=>[480+460*x[0],217-460*x[1]].join(','),parts=slice(t,y).polygons;
 let path=[];
 const rim=[7,6,8,0,3,2,7];
 for(let k=0;k<6;k++){
    let tri=[pts[20],pts[rim[k]],pts[rim[k+1]]];
    for(let j=0;j<3;j++){
      let a=tri[j],b=tri[(j+1)%3],r=(y-a[1])/(b[1]-a[1]);
      if(r>=0&&r<=1)path.push([a[0]+r*(b[0]-a[0]),a[2]+r*(b[2]-a[2])])
    }
 }
 path.sort((a,b)=>a[0]-b[0]);let line=path.map(m).join(' ');
 let svg='<polygon fill="#ccd3d4" points="0,0 0,217 '+line+' 960,217 960,0"/>';
 for(let [i,poly] of parts)svg+='<polygon points="'+poly.map(m).join(' ')+'" fill="'+colors[i]+'" stroke="'+colors[i]+'" stroke-width=".85"><title>'+names[i]+'</title></polygon>';
 svg+='<polyline points="'+line+'" fill="none" stroke="#242d37" stroke-width="2.4" stroke-dasharray="7 5"/>';
 svg+='<g text-anchor="middle" font-family="system-ui" font-size="18" fill="#304449"><text x="480" y="31">Old cell B</text><text x="480" y="415">Old cell A</text></g>';
 $('view').innerHTML=svg;$('to').textContent=(t*100).toFixed(0)+'%';$('yo').textContent=y.toFixed(2);
 let f=.35*(1-(1-t)**3);$('pv').textContent=f.toFixed(3);$('ov').textContent=(2-f).toFixed(3);
}
$('tt').oninput=redraw;$('yy').oninput=redraw;redraw();
</script></html>"""
p=Path('pocket_section.html')
with p.open('x',encoding='utf8') as f:
    f.write(view.replace('__POINTS__',json.dumps(Y.tolist())).replace('__CELLS__',json.dumps(C)))
