import json,os,glob,numpy as np
for p in sorted(glob.glob(os.path.expanduser('~/mnt/ordinary5_Grown32k01/**/profiles.jsonl'),recursive=True)):
    R=[]
    for l in open(p):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['sweeps']%40==0:R.append((r['sweeps'],[x['V'] for x in r['slots']]))
    if not R:continue
    T=np.array([r[0] for r in R]);A=np.array([r[1] for r in R],float);print(p.split('Grown32k01/')[1],T[0],T[-1])
    for b in np.arange(0,T[-1],4000):
        m=(T>b)&(T<=b+4000)
        if m.sum()<5:continue
        for j in(0,1):
            v=A[m,j].mean(0);s=(np.roll(v,1)+v+np.roll(v,-1))/3;q=int(s.argmax());h=s.min()+(s.max()-s.min())/2;w=1;k=1
            while s[(q+k)%40]>h:w+=1;k+=1
            k=1
            while s[(q-k)%40]>h:w+=1;k+=1
            pk=[i for i in range(40) if s[i]==s[(i+np.arange(-3,4))%40].max() and s[i]>1.0*v.mean()]
            print('  %5d web%d total %d peak layer %d (%d) width ~%d full10 %.0f%% humps %s %s thin(<150) %d'%(b+4000,j+1,v.sum(),q,s[q],w,100*np.sort(v)[::-1][:10].sum()/v.sum(),pk,[int(s[i]) for i in pk],(v<150).sum()))
    if T[-1]:print('   last web1',' '.join('%d'%x for x in A[-15:,0].mean(0)));print('   last web2',' '.join('%d'%x for x in A[-15:,1].mean(0)))
