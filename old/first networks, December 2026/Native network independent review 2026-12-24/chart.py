"""Produce a local mobile-friendly view of all eight series."""
from pilot import out,BASE
import json
from html import escape
colors={2:'#705395',3:'#006659',4:'#155599',5:'#ad481a'}
seeds=(24121,24122)
data={(seed,b):[r['summary'] for r in json.loads((out/f'seed{seed}_b{b}.growth.json').read_text())] for seed in seeds for b in colors}
def plot(seed,key,title,bot,top,inc,factor,unit='',diamond=None):
    x=lambda i:42+36*i
    y=lambda v:199-175*(v-bot)/(top-bot)
    s=f'<figure><figcaption>{title}</figcaption><svg viewBox="0 0 350 246" role="img" aria-label="{title}, seed {seed}">'
    for i in range(round((top-bot)/inc)+1):
        v=bot+i*inc
        s+=f'<path d="M42 {y(v)}H330" stroke="#dbe5e2"/><text text-anchor="end" x="36" y="{y(v)+4}">{v:g}{unit}</text>'
    for i in range(0,9,2):s+=f'<text x="{x(i)}" y="218" text-anchor="middle">{100*i}</text>'
    s+='<text x="186" y="239" text-anchor="middle">Sweeps after preparation</text>'
    if diamond is not None:
        s+=f'<path d="M42 {y(diamond)}H330" stroke="#414b4a" stroke-dasharray="3,3"/><text x="46" y="{y(diamond)-5}">Diamond</text>'
    for b in [2,5,4,3]:
        vals=[q[key]*factor for q in data[seed,b]]
        assert all(bot<=v<=top for v in vals)
        coords=' '.join(f'{x(i)},{y(v):.2f}' for i,v in enumerate(vals))
        s+=f'<polyline points="{coords}" fill="none" stroke="{colors[b]}" stroke-width="{3 if b==3 else 1.8}"/>'
        for i,v in enumerate(vals):
            s+=f'<circle cx="{x(i)}" cy="{y(v)}" r="{3 if b==3 else 2.3}" fill="{colors[b]}"><title>{b} bits at {100*i} sweeps, {v:.2f}{unit}</title></circle>'
    return s+'</svg></figure>'
html="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Native network | Paired histories</title>
<style>
body{font:16px/1.5 system-ui,sans-serif;margin:auto;max-width:960px;padding:22px;color:#182c2e;background:#f8faf9}
h1{line-height:1.1;letter-spacing:-.03em}h2{margin:28px 0 6px}p{max-width:74ch}small{color:#486568}
section{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,315px),1fr));gap:12px}
figure{margin:0;padding:12px 9px 4px;border:1px solid #dae4e1;background:white;border-radius:10px}
figcaption{padding-left:6px;font-weight:600;font-size:15px}svg{display:block;width:100%}text{font:12px system-ui;fill:#455960}
nav{position:sticky;top:0;background:#f8faf9;padding:10px 0;display:flex;flex-wrap:wrap;gap:15px;font-weight:650;z-index:1}
</style><small>24 DECEMBER 2026 &nbsp; / &nbsp; NATIVE NETWORK</small>
<h1>How much of the scrambled side recovers?</h1>
<p>Within each seed, all four histories start from the same prepared network. The thicker green line shows the proposed three space bits per loop. Every run uses one time bit and charges for turns.</p>"""
html+='<nav>'+''.join(f'<span style="color:{c}">● {b} bits</span>' for b,c in colors.items())+'</nav>'
for seed in seeds:
    html+=f'<h2>Seed {seed}</h2><section>'
    html+=plot(seed,'six','Six-loop share, whole network',0,100,20,100,'%')
    html+=plot(seed,'six_prep_A','Six-loop share, scrambled A sites',0,100,20,100,'%')
    html+=plot(seed,'six_other_A','Six-loop share, other A sites',0,100,20,100,'%')
    html+=plot(seed,'ball5','Mean cells within five hops',104,128,4,1,diamond=109)
    html+='</section>'
html+="""<h2>How to read the curves</h2><p>The first three charts count how many corners lie on six-step loops. The last one counts how much of a 128-cell slice is accessible within five steps. Reaching more cells can reflect shortcuts. Only the whole-network share enters the original 90% and 10% decision thresholds.</p>
<p>Each point covers all 12 time slices. Labels track the initial A sites through rewiring. The 24 preparation sweeps precede the plots. These two small networks cannot determine equilibrium or dimension.</p></html>"""
with (BASE/'paired_histories.html').open('x',encoding='utf-8') as f:f.write(html)
