import numpy as np, csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
navy='#182f45';teal='#007364';red='#ab4924';gray='#69798c'
fig,(a,b)=plt.subplots(2,1,figsize=(9.1,5.9),sharex=True)
fig.subplots_adjust(top=.82,right=.96,bottom=.16,left=.11,hspace=.57)
with open('filter_bins.csv') as f: rows=list(csv.DictReader(f))
for ax,tag in [(a,'0.85'),(b,'0.99')]:
    ax.spines[:].set_visible(False)
    ax.grid(axis='y',color='#dfe8ed');ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=5,colors=navy)
    for t,col,lab in [('0.0',gray,'Prepared volume'),('1.0',teal,'One time unit later')]:
        p=np.zeros(501)
        for row in rows:
            if row['r']==tag and row['t']==t and row['N']=='498':
                p[int(row['volume'])]=float(row['mass'])
        # aggregate by four for legibility
        y=p[:500].reshape(-1,4).sum(1)*100
        x=np.arange(0,500,4)+1.5
        if t=='0.0':
            ax.fill_between(x,0,y,step='mid',color=col,alpha=.29,label=lab)
        else:
            ax.step(x,y,where='mid',lw=2,color=col,label=lab)
            mean=np.arange(len(p))@p
            ax.axvline(mean,c=red,ls='--',lw=1.6,label='Later mean')
    ax.set(xlim=(0,351),ylim=(0,None))
    ax.set_title(('Two separated groups' if ax==a else 'Overlapping outcomes')+'    /    r = '+tag,loc='left',color=navy,weight='bold',fontsize=11)
b.set_xlabel('Total volume in units of the model',color=navy,labelpad=7)
fig.text(.036,.5,'Probability per four units (%)',rotation=90,color=navy,ha='center',va='center',fontsize=10)
fig.text(.5,.947,'A rising mean can hide opposite directions',ha='center',fontsize=15,weight='bold',color=navy)
fig.legend(*a.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.934),ncol=3,frameon=False)
fig.text(.5,.035,'Both tests start on a shell of 98 units before the energy filter. The filter has no preferred direction.',ha='center',fontsize=9,color=gray)
with Path('directions.png').open('xb') as f: fig.savefig(f,format='png',dpi=144)
