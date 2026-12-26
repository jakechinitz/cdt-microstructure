"""Use saved states only. Emit a self-contained HTML comparison of six snapshots."""
from layers import *
import json
views={}
for name,label in [('noisy','Nine overlapping waves'),('unequal','Unequal starting volumes'),('pulse','Single pulse'),('rate','Uneven expansion'),('curved','Curved initial slice'),('mixed','Shape and motion')]:
    z=np.load(here/('unequal_4096.npz' if name=='unequal' else 'A/'+name+'4096.npz'))
    frames=[]
    for t in (0.,.25,.5,1.,2.,3.):
        y=z[str(t)];X,s,P,k,u,w,v,r=y
        stats=diagnostic(y,2*np.pi/4096,3.)
        vol=np.exp(X+2*s)
        def line(x): return np.round(x[::8],8).tolist()
        frames.append(dict(t=t,profile=[line((k+2*u)/3),line(vol/vol.mean()),line(w)],**stats))
    views[label]=frames
template=(here/'view.template').read_text(encoding='utf8')
with (here/'Uneven expansion.html').open('x',encoding='utf8') as f:f.write(template.replace('/*DATA*/',json.dumps(views,separators=(',',':'))))
