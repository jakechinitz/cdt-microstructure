from pathlib import Path
import sys,os,json,math,numpy as np
root=Path('C:/cdt_phase_test');sys.path.insert(0,str(root/'anchor_128k_2026-12-17/tools'))
import read_71_a4_revised as R
def read(p):return json.loads(Path(p).read_bytes())
prior=read('../H1-H4 archive reassessment/readings.json')['runs']
names=['C15','C40','H1','H2','H3','H4']
def region(name):
    a=prior[name];d=root/'large_volume_2026-12-08/runs'/name
    s=int((d/'start_sweep.txt').read_text())
    start,end=(397500,597500) if name[0]=='H' else (100000,300000)
    obs=[x for x in map(json.loads,open(d/'op2_log.jsonl'))if start<x['sweep']-s<=end]
    assert len(obs)==80
    if name[0]=='H':I=a['arc'];k=I.index(a['fixed_arc'][0]);sg=a['sign']
    else:
        I=R.a.arcs(obs)[0];w=R.A3.windows(R.A3.profile(obs,I));k=int(np.argmax(np.abs(w)));sg=int(np.sign(w[k]))
    return obs,I,k,sg
def line(x,I):
    t=np.arange(len(I));a=np.log(x[I])
    return a-np.polyval(np.polyfit(t,a,2),t)
def on_arc(x,I,k,sg):
    return float(sg*R.A3.windows(line(x,I))[k])
def odd(name):
    obs,I,k,sg=region(name)
    # Mean log profile and detrending over the same active span. Extend polynomial to the three extra slices.
    a=np.mean(np.log([x['O'] for x in obs]),axis=0)
    t=np.arange(len(I))
    J=np.arange(k-3,k+11);vals=a[(J+I[0])%80]-np.polyval(np.polyfit(t,a[I],2),J)
    out=[]
    for b in [1,3,5,7]:
        avg=np.convolve(vals,np.ones(b)/b,mode='same')[3:11]
        y=float(np.dot(avg,(-1.)**np.arange(k,k+8))*sg/8)
        out.append(y)
    if name[0]=='H':assert abs(out[0]-prior[name]['late']['peak'])<1e-9
    return out
def maxarc(x):
    start=np.argmax([sum(np.roll(x,-i)[:8]) for i in range(80)])
    return (np.arange(8)+start)%80
def dual(name,snap):
    rows,I,k,sg=region(name)
    out=[]
    for r in snap:
        assert r['name']==name
        J=maxarc(r['nv']);each={}
        for n,g in r['ms'].items():
            g=np.asarray(g)
            each[n]=dict(contrast=on_arc(g,I,k,sg),spread=float(np.average(g[J],weights=np.array(r['mass'])[J])),fixed=float(np.mean(g[I[k:k+8]])))
        out.append(dict(t=r['t'],peak=on_arc(np.array(r['O']),I,k,sg),metrics=each))
    return out
def modes(name):
    p=read(name+'/read.json')
    x=np.array([r['prof'] for r in map(json.loads,open(name+'/profile.jsonl'))])
    amp=np.abs(np.fft.rfft(x/x.sum(1)[:,None],axis=1)[:,1:3])
    return dict(gap=p['gap'],R=p['R'],width=p['fit']['w'],bad=p['bad'],neff=p['fit']['n_eff'],z=p['z'],
                halves=p['halves_raw'],data=p['diagnostics'],amp_var=[q.var(0,ddof=1).tolist() for q in (amp,amp[:500],amp[500:])])
def ratios(m):
    z={}
    for n in ['H3','H4']:
        z[n]={}
        for key in ['calibrated','power','raw','amp_var']:
            def get(i):
                if key=='amp_var':return np.array(m[i]['amp_var'])
                return np.array([r[key] for r in m[i]['data']])
            z[n][key]=(2*get(n)/(get('H1')+get('H2'))).tolist()
    return z
if __name__=='__main__':
    g=list(map(json.loads,open('graphs.jsonl')));assert len(g)==24
    z={}
    for name in names:
        samples=dual(name,[x for x in g if x['name']==name])
        assert len(samples)==4
        z[name]=dict(odd=odd(name),samples=samples)
        print(name,'blocked',np.round(odd(name),4))
        for attr in ['contrast','spread']:
            y=np.array([[m[attr] for m in r['metrics'].values()] for r in samples])
            print(attr,np.round(y.mean(0),5),np.round(y[:2].mean(0),5),np.round(y[2:].mean(0),5))
    m={r:modes(r)for r in names[2:]};r=ratios(m)
    with open('scale.json','x')as f:json.dump(dict(graph=z,gravity=m,ratios=r),f,indent=1)
