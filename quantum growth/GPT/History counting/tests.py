from pathlib import Path
import csv,math,numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import logsumexp
def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def write(name,rows):
    with open(name+'.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
A={r['name']:r for r in read('actions')}
rows=[]
for tag,j in [('12',0),('122',0),('12',1)]:
    left,right=[A[tag+'_'+s+('0' if tag=='122' else '')+'_1.15_1.95_'+str(j)] for s in '12']
    for a in [left,right]:
        assert max(map(float,[a[i] for i in ['bad_e','bad_l','bad_walls','missing','delta_walls','disjoint_rings','delta_len','tick_diffs']]))==0.
    diff=lambda key:float(left[key])-float(right[key])
    for k in [.0459,.0768]:
        theta=k*diff('total')
        rows.append(dict(thread=tag,choice=j,k=k,dC=diff('total'),dV=diff('volume'),theta=theta,
                         fraction_of_aligned=abs(np.cos(theta/2)),euclidean_ratio=math.exp(theta)))
        print(rows[-1])
write('phases',rows)
rows=[]
for q in [-2.1,-2,-1.98,0,1.98,2,2.1]:
    om=np.sqrt(4.-q*q+0j)
    pole=(2*np.arctan2(om.real,-q)/om.real if -2<q<2 else (1. if q==-2 else (2*np.arctanh(om.imag/(-q))/om.imag if q<-2 else np.inf)))
    for N in [32,128,512]:
        x=np.arange(1.,N+2)
        E,U=eigh_tridiagonal(q*x,-x[:-1])
        beta=.5
        analytic=np.exp(-q*beta/2)/(np.cos(om*beta/2)+q*np.sin(om*beta/2)/om if om else 1+q*beta/2)
        # Small-beta vacuum series computed with a truncated basis small enough to prevent overflow.
        if N==32:
            numerical=np.exp(-beta*E)@(U[0]**2)
            assert abs(numerical-analytic)<1e-8
        rows.append(dict(q=q,N=N,Emin=E[0],Emax=E[-1],ln_trace_half=logsumexp(-.5*E),vacuum_pole=pole))
write('euclidean',rows)
a=read('variation')
def lookup(l,d,q,t,N):
    return next(float(i['V']) for i in a if i['law']==l and float(i['d'])==d and float(i['q_over_g'])==q and float(i['gt'])==t and i['cutoff']==str(N))
for l,N,M in [('neighbours',208,112),('alternating',640,320)]:
    for q in [0.,-1.98]:
        print(l,q,'worst relative change at 2',max(abs(lookup(l,d,q,2.,M)/lookup(l,d,q,2.,N)-1) for d in [0,.01,.05,.1,.25,.5]))
print('worst norm',max(float(i['norm_error']) for i in a))
def curves():
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    navy='#18324a';ink='#007b76';red='#bd5324'
    plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'font.size':10})
    fig,axes=plt.subplots(1,3,figsize=(12,4.7))
    fig.subplots_adjust(left=.065,right=.98,bottom=.22,top=.70,wspace=.32)
    fig.text(.05,.90,'Which relationships survive a birth?',fontsize=19,weight='bold')
    fig.text(.05,.813,'The grey paths are identical in both webs. The inherited link can land at two different positions.',fontsize=11)
    for i,title in enumerate(['Insert before','Insert after']):
        ax=axes[i];ax.set_title(title,loc='left',fontweight='bold');ax.set_axis_off()
        ax.set(xlim=(-.65,1.9),ylim=(-.38,3.8))
        for x,y in [(0,[0,1.5,3]),(1,[0,1,2,3])]:
            for s,t in zip(y,y[1:]):
                ax.annotate('',(x,t),(x,s),arrowprops=dict(arrowstyle='->',lw=1.5,color='#81919d',shrinkA=6,shrinkB=6))
            ax.scatter([x]*len(y),y,s=95,color=navy,zorder=3)
        for y in [0,3]:ax.annotate('',(1,y),(0,y),arrowprops=dict(arrowstyle='->',color='#81919d',lw=1.4,shrinkA=6,shrinkB=6))
        ax.annotate('',(1,2-i),(0,1.5),arrowprops=dict(arrowstyle='->',color=ink,lw=2.6,shrinkA=6,shrinkB=6))
        ax.scatter([0,1],[1.5,2-i],s=95,color=ink,zorder=4)
        ax.scatter([1],[1+i],s=95,color=red,zorder=4)
        ax.text(1.15,1+i,'New',color=red,va='center');ax.text(1.15,2-i,'Continues',color=ink,va='center')
        ax.text(-.38,0,'Start',va='center');ax.text(1.15,3,'End',va='center')
        ax.text(.46,-.37,str(2-i)+' short, '+str(1+i)+' long',ha='center',fontsize=9)
    ax=axes[2];ax.set_title('10% variation, q = 0',loc='left',fontweight='bold')
    for l,N,d,col,label in [('fixed','exact',.1,ink,'Fixed by line'),('fixed','exact',0,navy,'Uniform'),('neighbours',208,.1,red,'Neighbours'),('alternating',640,.1,'#775694','Alternating')]:
        ts=[float(i['gt']) for i in a if i['law']==l and float(i['d'])==d and float(i['q_over_g'])==0 and i['cutoff']==str(N) and float(i['gt'])<=2]
        ax.plot(ts,[lookup(l,d,0,t,N) for t in ts],lw=2,color=col,label=label,ls='--' if not d else '-')
    ax.set(xlabel='Time × g',ylim=(0,335),xlim=(0,2),ylabel='Mean units')
    ax.tick_params(length=0);ax.grid(axis='y',alpha=.22)
    ax.legend(frameon=False,fontsize=8,loc='upper left')
    fig.text(.05,.055,'Left and centre show the local connections. Right shows separate reduced models with 20 starting units.',fontsize=10)
    fig.savefig('comparison.png',dpi=140)
curves()
