from motif import *
import math
from evolution import get
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def load(d,cap,k=.0459,lam=0,s=0,K=90):
    return np.loadtxt('data/d%d_N%d_k%g_l%g_s%g_K%d.csv'%(d,cap,k,lam,s,K),delimiter=',',skiprows=1)
def metric(t):
    # Complete continuing single cone, sampled between integer ranks.
    result=0.
    for m in range(max(0,int(t)-6),int(t)+6):
        for j in range(4):
            number=math.comb(3,j)*math.comb(m-1,j-1) if m>=j>0 else int(m==j==0)
            result+=number*np.interp(t-m+j,ts,response[j],left=0,right=0)
    return result
def run():
    for d,N,small in [(3,21,17),(4,15,12)]:
        m,G,ct=get(d,N)
        a,b=G.nonzero()
        v=m[:,1];n=m[:,0].astype(int)
        assert np.all(n[a]+1==n[b])
        assert np.all((v[b]>=v[a])&(v[b]-v[a]<=3))
        change=v[b]-v[a]
        # Exact over all one-event neighbours in the finite graph.
        D=np.bincount(np.r_[a,b],np.tile(change,2))
        S=np.bincount(np.r_[a,b],np.tile(change**2,2))
        if d==3:
            assert np.all(D<=3+2*np.sqrt(6*v)+1e-10)
        rr=[]
        for vol in np.unique(v):
            ids=np.where((v==vol)&(n<N))[0]
            if len(ids):rr.append([vol,len(ids),D[ids].mean(),D[ids].max(),S[ids].mean()])
        np.savetxt('data/response%d.csv'%d,rr,delimiter=',',header='links,states,mean_abs_changes,max_abs_changes,mean_squared_changes',comments='')
        z=load(d,N);zz=load(d,small);other=load(d,N,K=108)
        for t in (1.,1.5,2.,2.25):
            i=int(40*t)
            print(d,t,'links',round(z[i,3],6),'cut diff %',round(100*abs(1-zz[i,3]/z[i,3]),5),'instantaneous log growth',round(20*np.log(z[i+1,3]/z[i-1,3]),5))
        print('K error',abs(z-other).max())
    data=[]
    for level in [0,1,2,4,8,16,32,64,128,256,512,1024]:
        v=metric(level+1.5)
        B=3*math.comb(level+2,2)
        data.append([level,level+1.5,B,v,v/B])
    print('cone',data[3::3])
    np.savetxt('data/cone.csv',data,delimiter=',',header='level,tick,open,volume,ratio',comments='')
    for file in Path('data').glob('d*.csv'):
        z=np.loadtxt(file,delimiter=',',skiprows=1)
        assert abs(z[:,-2:]).max()<1.e-9
    for step in [.08,.04,.02,.01]:
        z=np.loadtxt('branches_%g.csv'%step,delimiter=',',skiprows=1)
        print(step,'tree growth',np.log(z[-1,1]/z[round(10/step)-1,1])/2,'relative sd',z[-1,2]/z[-1,1])
def figure():
    navy='#12354d';teal='#00857e';orange='#b64917'
    plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'font.size':10})
    fig,ax=plt.subplots(1,3,figsize=(13.2,4.9))
    fig.subplots_adjust(left=.055,right=.985,bottom=.22,top=.72,wspace=.32)
    fig.text(.045,.885,'Do persistent links produce exponential growth?',fontsize=20,weight='bold')
    fig.text(.045,.805,'When paths meet, they share a new event. The tree control gives every path its own descendants.',fontsize=11)
    for a in ax:
        a.grid(axis='y',alpha=.28);a.set_axisbelow(True);a.tick_params(length=0,pad=4)
    a=ax[0]
    z=load(3,21)[:91];t=z[:,0]
    a.fill_between(t,np.maximum(0,z[:,3]-z[:,4]),z[:,3]+z[:,4],color=teal,alpha=.14)
    a.plot(t,z[:,3],color=teal,lw=3,label='Web cost')
    a.plot(t,load(3,21,0)[:91,3],color=navy,ls='--',label='Zero cost')
    a.legend(loc='upper left',frameon=False)
    a.set(xlabel='Evolution parameter τ',xlim=(0,2.25),ylim=(0,22))
    a.set_title('Mean extra live links',loc='left',weight='bold')
    a=ax[1]
    for d,N,stop,c,l in [(3,21,2.25,teal,'One sheet'),(4,15,1.5,orange,'With stacks')]:
        y=load(d,N)
        x=y[1:-1,0]
        q=(x>=.75)&(x<=stop)
        a.plot(x[q],20*np.log(y[2:,3]/y[:-2,3])[q],color=c,lw=2.5,label=l)
    a.legend(loc='upper right',frameon=False)
    a.set(xlabel='Evolution parameter τ',ylim=(0,3.6))
    a.set_title('Fractional growth per unit τ',loc='left',weight='bold')
    a=ax[2]
    for step,c in [(.04,orange),(.01,navy)]:
        b=np.loadtxt('branches_%g.csv'%step,delimiter=',',skiprows=1)
        a.semilogy(b[:,0],b[:,3],lw=2,color=c,label='Step '+str(step))
    a.legend(loc='upper left',frameon=False)
    a.set(xlabel='Evolution parameter τ',ylim=(1,5e9))
    a.set_title('Tree control · live tips, log scale',loc='left',weight='bold')
    fig.text(.045,.043,'Shading shows one standard deviation. The first two panels stop before strong cutoff effects. Live links measure channel capacity.',fontsize=10)
    fig.savefig('results.png',dpi=140)
if __name__=='__main__':run();figure()
