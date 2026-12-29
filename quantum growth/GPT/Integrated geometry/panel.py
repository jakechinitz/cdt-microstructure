from review import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
navy='#132f45';teal='#08786f';rust='#ac492b';gold='#eab949';grey='#506070'
data=read('moments.csv');geom=read('pairmesh.csv');states=read('states.csv')
assert len(geom)==216
summary={}
for r in [.99,.85,1.]:
    z=sub(data,r=r,cap=448)
    low=sub(data,r=r,cap=320)
    a=sub(geom,r=r,t=0)
    b=sub(geom,r=r,t=z[-1]['t'])
    assert len(a)==len(b)==24
    result={k:mean(b,k)/mean(a,k) for k in ['vertices','tetra','hops','diffusion','hub']}
    result['exact_vertices']=z[-1]['mean']/98
    result['exact_mean_scale']=z[-1]['mean_length']
    result['tetra_scale']=np.mean([row['tetra']**(1/3) for row in b])/np.mean([row['tetra']**(1/3) for row in a])
    result['cap_change']=max(abs(i['mean']/j['mean']-1) for i,j in zip(low,z))
    summary[str(r)]=result
with open('lengths.json','x') as f:json.dump(summary,f,indent=2)
fig,axes=plt.subplots(1,2,figsize=(10.8,4.9))
for ax in axes:
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=5,colors=grey,labelsize=9)
    ax.grid(axis='y',alpha=.2)
    ax.set_axisbelow(True)
ax=axes[0]
for col,r in [(teal,.85),(rust,.99)]:
    z=sub(data,r=r,cap=448)
    approx=sub(states,r=r,K=48,degree=1)
    ax.plot([row['t'] for row in z],[row['sd'] for row in z],'-o',lw=2.1,color=col,ms=4)
    ax.plot([row['t'] for row in approx],[row['sd'] for row in approx],'--',lw=2,color=col)
ax.set_xticks([0,.5,1,1.5,2])
ax.set_xlabel('Model time',color=grey)
ax.set_ylabel('Standard deviation of total count',color=grey)
ax.set_title('Independent regions miss the spread',color=navy,loc='left',weight='bold',fontsize=12,pad=13)
ax.legend(handles=[Line2D([],[],color=navy,label='Exact pair'),Line2D([],[],color=navy,linestyle='--',label='Independent')],loc='upper left',frameon=False,fontsize=9)
ax=axes[1]
for sign,r,col in [(-1,.99,rust),(1,.85,teal)]:
    a=summary[str(r)]
    y=np.array([100*(a[k]-1) for k in ['exact_vertices','hops','diffusion']])
    x=np.arange(3)+.18*sign
    ax.bar(x,y,width=.345,color=col)
    for i,j in zip(x,y):
        ax.text(i,max(0,j)+1.8,f'{j:+.1f}%',ha='center',fontsize=9,color=col,weight='bold')
ax.axhline(0,color=grey,lw=.7);ax.set_ylim(-3,87)
ax.set_title('How far apart did cells get?',color=navy,loc='left',weight='bold',fontsize=12,pad=13)
ax.set_xticks(range(3),['Mean count','Mean path','Diffusion length'])
ax.set_yticks([0,20,40,60,80],['0','20%','40%','60%','80%'])
fig.suptitle('A larger count can coexist with almost unchanged distances',fontsize=16,weight='bold',color=navy,y=.98)
fig.legend(handles=[Patch(facecolor=rust,label='Original   r = 0.99, through time 2'),Patch(facecolor=teal,label='Comparison   r = 0.85, through time 1.5')],frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.5,.917))
fig.text(.5,.026,'Two quantum regions. Lengths use 24 stratified samples per snapshot on a periodic 3D mesh with an assumed reconnection rule.',ha='center',fontsize=9,color=grey)
fig.subplots_adjust(top=.725,left=.075,bottom=.174,right=.975,wspace=.23)
with open('panel.png','xb') as f:fig.savefig(f,dpi=145)
