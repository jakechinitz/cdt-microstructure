import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,csv
def select(p,**kw):
    with open(p) as f:
        return [r for r in csv.DictReader(f) if all(float(r[k])==v for k,v in kw.items())]
def col(rows,k):return np.array([float(r[k]) for r in rows])
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.6))
fig.subplots_adjust(left=.075,bottom=.21,right=.97,top=.72,wspace=.24)
for ax in (a,b):
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True);ax.grid(axis='y',color='#d9e1e9')
    ax.tick_params(length=0,pad=5,colors='#354556')
for flag,c,l in [(0,'#00786d','Fixed price per unit'),(1,'#ad4e20','Price follows available moves')]:
    u=select('extended.csv',cap=416,alpha=flag,initial=6)
    s=select('matched.csv',cap=312,gt=5,alpha=flag)
    s=[r for r in s if 8<=float(r['volume'])<=40]
    a.plot(np.r_[0,col(u,'gt')],100*np.r_[0,col(u,'p_reached_or_above')],'.-',lw=2.5,ms=9,color=c,label=l)
    b.plot(col(s,'volume'),100*col(s,'imbalance'),'.-',color=c,lw=2,ms=4)
    print(l,[(r['volume'],r['imbalance']) for r in s if r['volume'] in ['20','40']])
a.set(ylabel='Probability (%)',xlabel='Time in units of 1/g',ylim=(-.5,73),xlim=(-.04,3.05))
b.set(ylabel='Mean height gap / volume (%)',xlabel='Total units at gt = 5',ylim=(0,55),xticks=[8,16,24,32,40])
a.set_title('Shorter line now level or ahead',weight='bold',color='#193249',pad=9)
b.set_title('Unevenness at the same volume',weight='bold',color='#193249',pad=9)
fig.text(.5,.94,'Same reversible moves, different return energies',weight='bold',ha='center',color='#193249',fontsize=15)
fig.legend(*a.get_legend_handles_labels(),ncol=2,loc='upper center',frameon=False,bbox_to_anchor=(.5,.914))
fig.text(.5,.045,'Left starts with a six-unit lead. Right starts level and groups outcomes by final size. Each line has one base unit.',ha='center',fontsize=9)
with open('comparison.png','xb') as f:fig.savefig(f,format='png',dpi=130)
