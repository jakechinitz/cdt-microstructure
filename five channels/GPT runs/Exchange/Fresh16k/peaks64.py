"""Read the same declared locations on moving 64k trajectories, preserving layer numbering."""
from clearance import *
from hump_progress import profile
def windows():
    path=src.parent/'exchange5_Ofresh200k01'
    count=0
    selected=[]
    for t in monitor.stream(path,12500+first):
        count+=1
        check([s['id'] for s in t['slots']]==[0,2] and t['sweeps']==50000+count*4,'continuity')
        if count%10==0:selected.append([s['V'] for s in t['slots']])
        if t['sweeps']==125000:break
    check(count==18750,'incomplete')
    out=[]
    for j in [0,1]:
        v=np.array(selected)[:,j,:];frac=v/v.sum(1,keepdims=True)
        # 9-layer neighborhoods centred on the three nominated positions
        sector=np.stack([frac[:,(c+np.arange(-4,5))%80].sum(1) for c in [2,21,50]],1)
        common=profile(v)
        idx=(np.arange(80)[:,None]+np.arange(9))%80
        sm=frac[:,idx].sum(2)
        for start,end in [(50000,75000),(75000,100000),(100000,125000),(120000,125000)]:
            q=slice((start-50000)//40,(end-50000)//40)
            z=common[q];y=v[q].mean(0)
            out.append(dict(id=j*2,window=[start,end],effective=float(z[:,0].mean()),best20=float(z[:,1].mean()),
              first=float(z[:,2].mean()),first_dominant=float((z[:,4]==1).mean()),
              top9=float(100*sm[q].max(1).mean()),fixed9_at_2_21_50=(100*sector[q].mean(0)).tolist(),
              peak_layer=int(y.argmax()),peak_layer_size=float(y.max()),distance_to_uniform=float(.5*np.abs(frac[q]-1/80).sum(1).mean())))
    return out
if __name__=='__main__':
    r=windows()
    d.write(base/'peaks64.json',r)
    for x in r:print(x['id'],x['window'],round(x['best20'],1),round(x['top9'],1),np.round(x['fixed9_at_2_21_50'],1),x['peak_layer'],round(x['peak_layer_size']),round(x['first'],3))
