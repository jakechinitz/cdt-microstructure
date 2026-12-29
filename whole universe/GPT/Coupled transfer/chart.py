from validate import *
import matplotlib.pyplot as plt
a=list(csv.DictReader(open('ratios.csv')))
data=list(csv.reader(open('holdout.csv')))[1:]
fig,axes=plt.subplots(1,2,figsize=(10,4.4))
fig.subplots_adjust(left=.095,right=.975,bottom=.21,top=.79,wspace=.35)
ink='#142c40';teal='#087869';rose='#b84937'
fig.text(.04,.924,'Moving volume while keeping the same vertices',weight='bold',size=16,color=ink)
ax=axes[0]
for i,(k,label,c) in enumerate([('brief','Short','#7da4bc'),('extended','Long',rose)]):
    y=[float(r['rate']) for r in a if r['test']==k][:5]
    ax.bar(np.arange(5)+.18*(2*i-1),y,.35,label=label,color=c)
ax.axhline(1,color=ink,ls='--',lw=1)
ax.set(xticks=np.arange(5),xticklabels=['Thin','Spread','A','B','Pooled'],ylim=(0,1.85))
ax.set_title('Profile movement per second',loc='left',weight='bold',color=ink)
ax.legend(frameon=False,ncol=2,loc='upper right')
ax.set_ylabel('Ratio to grouped sampler')
ax.text(4.42,1.04,'Grouped = 1',ha='right',color=ink,size=9)
ax=axes[1]
x,y=[np.array([amp(ints(r[j:j+10])) for r in data]).reshape(4,300) for j in [12,2]]
for i,(n,c) in enumerate(zip(['Thin','Spread','A','B'],[teal,rose,'#6c56a4','#ce8a14'])):
    ax.scatter(1.24489119*(x[i,50:]-x[i,:-50]),y[i,50:]-y[i,:-50],color=c,alpha=.35,s=9,label=n,lw=0)
ax.plot([-.37,.33],[-.37,.33],color=ink,lw=1,ls='--')
ax.set_title('Change over 1,000 sweeps',loc='left',weight='bold',color=ink)
ax.set(xlabel='Predicted from vertex counts',ylabel='Measured change in volume harmonic')
for ax in axes:
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=9)
    ax.grid(axis='y',color='#e5eaef',lw=.7);ax.set_axisbelow(True)
fig.text(.04,.035,'Left, 32 resets per start and horizon.     Right, saved grouped runs with overlapping windows. A and B are the contact starts.',size=9,color=ink)
fig.savefig('result.png',dpi=135)
