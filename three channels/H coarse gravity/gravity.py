import os,psutil,json,sys,math,contextlib,time
from pathlib import Path
import numpy as np
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
root=Path('C:/cdt_phase_test')
sys.path.insert(0,str(root/'match'))
import match_analysis as M,verdict as V
C=(16*math.log(2)/math.sqrt(3))/(186624*math.pi)**(1/3)
def R(t):return C*t['s0t']**(4/3)/t['k1']
lags=[1,2,3,5,7,9]
def variances(P,i0,w):
 avg=P.mean(0);a=np.flatnonzero(abs((np.arange(len(avg))-i0)/w)<.6*math.pi/2)
 rel=P/avg-1
 u=[]
 for delta in lags:
    i=a[:-delta];j=a[delta:]
    assert (j-i==delta).all()
    u.append(float(np.average(np.var(rel[:,j]-rel[:,i],axis=0,ddof=1),weights=avg[i]*avg[j])))
 return np.array(u)
def diag(p,f):
 i0=f['i0'];w=f['w']
 S=M.synthetic(80,f['A'],w,f['k1'],.001,20000,np.random.default_rng(12345))
 syn=M.centre(S,f['half_window'])[0]
 values=variances(p,i0,w);ref=variances(syn,i0,w)
 ratio=values/ref
 def powers(y):
    a=y-y.mean(0)
    return np.mean(abs(np.fft.rfft(a,axis=1)[:,1:3])**2,0)/y.sum(1).mean()**2
 return dict(lags=lags,raw=values.tolist(),reference=ref.tolist(),calibrated=(ratio/ratio[0]).tolist(),
             power=powers(p).tolist(),syn_power=powers(syn).tolist(),direct=(values/values[0]).tolist())
def main(name):
 src=root/'large_volume_2026-12-08/runs'/name
 start=int((src/'start_sweep.txt').read_text())
 d=Path(name);d.mkdir()
 t=d/'profile.jsonl'
 with (src/'profile.jsonl').open('rb') as f,t.open('xb')as o:
    for line in f:
        sw=int(line.split(b',',1)[0].split(b':')[1])-start
        if 397500<sw<=597500 and (sw-397500)%200==0:o.write(line)
 sw,P,n,m=M.load(str(t),0,1)
 assert np.array_equal(sw-start,np.arange(397700,597501,200))
 assert len(P)==1000 and (P.sum(1)*2==n).all() and abs(n-260000).max()<2600
 sys.argv=['match_analysis.py',str(t),'--json',str(d/'fit.json')]
 with (d/'fit.log').open('x') as fp, contextlib.redirect_stdout(fp):M.main()
 fit=json.loads((d/'fit.json').read_text())
 f=fit['result'];c=f['corrected'];hw=f['half_window']
 halves=V.halves(str(d),0,hw)
 (a,ea),(b,eb)=halves
 z={key:V.z(a[key],ea[key],b[key],eb[key]) for key in ('s0t','k1','xi')}
 bad=[k for k,q in z.items() if not abs(q)<=3]
 if not 2.5<=f['w']<=10:bad.append('width')
 if not 0<=f['fit_rms_rel']<=.05:bad.append('RMS')
 if not all(x['k1']>0 for x in (a,b,f,c)):bad.append('k1')
 Pc=M.centre(P,hw)[0]
 nonthin=P>.05*P.max(1)[:,None]
 gap=np.mean(np.any(sum(np.roll(nonthin,k,axis=1).astype(int) for k in range(8))==0,axis=1))
 res=dict(name=name,R=R(c),error=R(c)*math.hypot(4*c['s0t_err']/3/c['s0t'],c['k1_err']/c['k1']),
     naive=R(f),halves_raw=[R(a),R(b)],fit=f,halves=halves,z=z,bad=bad,gap=gap,geometric=(f['w']<=(80-8)/np.pi),
     diagnostics=[diag(Pc,f),diag(Pc[:500],dict(a,half_window=hw)),diag(Pc[500:],dict(b,half_window=hw))])
 with (d/'read.json').open('x')as fp:json.dump(res,fp,indent=1)
 print(name,round(res['R'],4),round(res['error'],4),'width',round(f['w'],3),'RMS',f['fit_rms_rel'],z,bad,flush=True)
if __name__=='__main__':
 for name in list(sys.argv[1:]):main(name)
