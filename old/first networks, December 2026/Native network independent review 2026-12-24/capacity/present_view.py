"""Standalone viewer comparing symmetry-corrected runs."""
import csv,json
from pathlib import Path
from collections import defaultdict
def records(key):
    with open('present_'+key+'.csv') as f:yield from csv.DictReader(f)
labels={'shared':'Shared','tag':'Event label','broad':'12 together','budget':'One budget','fast':'Faster interior'}
data=defaultdict(list);scores=defaultdict(list)
for table in ['series','scores']:
    for r in records(table):
        if r['model'] not in labels or r['boundary'] not in ('core','outer'):continue
        key=labels[r['model']]+(' · 174' if r['boundary']=='core' else ' · 6,377')
        a,b,c,d,e,u,v=map(float,(r[k] for k in 'same rearranged up30 up40 down10 unfinished bonds'.split()))
        x=[a,b,c+d,e,u,v,20+10*(c+2*d-e)/(1-u)]
        if table=='series':data[key].append([round(y,10) for y in x])
        else:scores[key].append(x)
for k in data:
    if len(data[k])==2049:data[k]=data[k][::2]
    assert len(data[k])==1025
late=[r for r in records('late') if r['model']!='core']
def spark(row):
    x=float(row['closed_N'])
    return f'<td>{x:.5f}</td><td><div style="width:{max(.1,abs(x-20)*460):.2f}px;height:10px;background:{"#007566" if x>20 else "#b7542d"}"></div></td>'
cells=''.join(f'<tr><td>{2*i}π to {2*i+2}π</td>'+spark(late[i])+spark(late[i+8])+'</tr>' for i in range(8))
page="""<!doctype html><html lang="en"><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Shared configurations • Capacity</title><style>
body{margin:0;background:#f3f5f1;color:#153343;font:16px/1.5 system-ui}main{margin:auto;max-width:1040px;padding:3vw}h1{font:normal clamp(32px,5vw,49px) Georgia;margin:16px 0}p{max-width:80ch}small{color:#506775}article{background:white;border-radius:16px;padding:22px;margin:22px 0}select{padding:7px;background:white;border:1px solid #849799;border-radius:7px;font:inherit;max-width:100%;margin:3px}svg,input{width:100%}table{font-size:14px;width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:right;padding:9px;border-bottom:1px solid #e7edef;white-space:nowrap}td:first-child,th:first-child{text-align:left}#left{color:#007566}#right{color:#a34d2a}div{overflow:auto}input{accent-color:#354e5d}
</style><main><small>CAPACITY • 24 DECEMBER 2026</small><h1>One opening, several futures</h1>
<p>Start with 20 cells and 40 bonds. Compare the shared web with a model retaining an event label, or test how the assembly rate and available moves affect each outcome. Each curve shows an instantaneous readout of uninterrupted evolution.</p>
<select id="left" aria-label="Teal run"></select><select id="right" aria-label="Orange run"></select>
<article><select id="what" aria-label="Observable"><option value="5">Bonds in the whole state</option><option value="6">Mean cells if complete</option><option value="2">Larger web probability</option><option value="3">Smaller web probability</option><option value="4">Unfinished probability</option></select>
<svg id="plot" viewBox="0 0 980 330" role="img" aria-label="Observable versus dimensionless time"></svg>
<input type="range" id="tick" aria-label="Time" max="1024" value="128">
<div id="table"></div></article>
<p>Rows marked early and late integrate each outcome over 0 to 2π and 2π to 4π. The mean cell count divides by completed weight. Unfinished changes still contribute to the bond count.</p>
<article><h2>What happens at the cutoff?</h2><p>Mean cells on completed webs over eight successive time windows in the larger calculation. Bars show distance from 20. Green indicates a gain and orange indicates a loss.</p><div><table><tr><th>Window</th><th>Saved moves</th><th></th><th>All bonds can reopen</th><th></th></tr>CELLS</table></div><p>Unlisted openings can only return to their parent in this control. Neither run includes a complete next layer.</p></article><small>6,377 includes new swaps and a second layer of joins. Neither boundary is a complete catalogue of all geometries. See SHARED_CONFIGURATIONS.md for assumptions and checks.</small></main>
<script>
const [D,S]=DATA,$=id=>document.getElementById(id),colors=['#007566','#b7542d'],sels=[$('left'),$('right')],t=$('tick');
for(const el of sels)for(const k of Object.keys(D))el.add(new Option(k,k));
sels[0].value='Shared · 6,377';sels[1].value='Event label · 6,377';
function view(){
let keys=sels.map(q=>q.value),i=+$('what').value,x=+t.value;
let y=keys.map(k=>D[k].map(r=>r[i]*(i<5?100:1))),ref=i===5?40:i===6?20:0;
let hi=Math.ceil(Math.max(...y.flat(),ref)),lo=Math.floor(Math.min(...y.flat(),ref));if(hi===lo)hi++;
let Y=v=>290-260*(v-lo)/(hi-lo),X=v=>58+893*v/1024;
let svg='';for(let j=0;j<=4;j++){
let val=lo+(hi-lo)*j/4;
svg+='<text x="50" text-anchor="end" y="'+(Y(val)+5)+'">'+Number(val.toFixed(2))+'</text><path stroke="#e0e6e8" d="M58 '+Y(val)+'H951"/><text text-anchor="middle" x="'+X(j*256)+'" y="318">'+(j?j+'π':'0')+'</text>'}
svg+='<path stroke="#82959a" stroke-dasharray="5 5" d="M58 '+Y(ref)+'H951"/>';
y.forEach((a,j)=>svg+='<polyline points="'+a.map((v,k)=>X(k)+','+Y(v)).join(' ')+'" fill="none" stroke="'+colors[j]+'" stroke-width="2"/>');
$('plot').innerHTML=svg+'<path d="M'+X(x)+' 28V290" stroke="#153343"/>';
let tab='<table><tr><th>gt = '+(x/256).toFixed(3)+'π</th><th>Same</th><th>Other 20</th><th>Larger</th><th>Smaller</th><th>Unfinished</th><th>Bonds</th><th>Cells if closed</th></tr>';
keys.forEach((k,j)=>[D[k][x],S[k][1],S[k][2]].forEach((r,l)=>tab+='<tr><td style="color:'+colors[j]+'">'+k+' · '+['now','early','late'][l]+'</td>'+r.map((v,h)=>'<td>'+(h<5?(v*100).toFixed(3)+'%':v.toFixed(3))+'</td>').join('')+'</tr>'));
$('table').innerHTML=tab+'</table>'}
for(const el of [...sels,$('what'),t])el.oninput=view;view();
</script></html>"""
with Path('present_view.html').open('x',encoding='utf8') as f:f.write(page.replace('CELLS',cells).replace('DATA',json.dumps([data,scores],separators=(',',':'))))
