exec(open('/tmp/gr.py').read().split("if __name__=='__main__':")[0])
import json,sys
H=os.path.expanduser('~/mnt/') if 'os' in globals() else None
S=ex('ordinary3_Grown32k01/settle/profiles.jsonl',(0,1),60000,300000,'sweeps',200)
M=ex('ordinary3_Grown32k01/measurement/profiles.jsonl',(0,1),0,97000,'sweeps',200)
for j in(0,1):
    P=np.concatenate([S[:,j],M[:,j]]);n=250
    print('web',j+1,'avg-shape width per 50k from 60k settling:',' '.join('%.1f'%meas(P[i:i+n])[0] for i in range(0,len(P)-n//2,n)))
