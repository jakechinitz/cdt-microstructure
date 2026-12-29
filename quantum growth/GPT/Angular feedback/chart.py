import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv,numpy as np
def rows(n):
    with open(n+'.csv') as f:return list(csv.DictReader(f))
x=rows('evolution');y=rows('ensemble')
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.5),gridspec_kw={'width_ratios':[1.2,1]})
navy='#193447';teal='#087769';rust='#ad4825'
for ax in [a,b]:
    ax.spines[:].set_visible(False);ax.grid(axis='y',alpha=.19);ax.set_axisbelow(True);ax.tick_params(length=0,pad=5,colors=navy,labelsize=9)
for cap,col in [('10',teal),('9',rust)]:
    for law in ['full','off']:
        z=[r for r in x if r['cap']==cap and r['law']==law]
        a.plot([float(r['t']) for r in z],[float(r['meanN']) for r in z],color=col if law=='full' else 'white',marker='o' if law=='full' else None,ls='-' if law=='full' else ':',lw=3 if law=='full' else 1,label='Limit '+cap if law=='full' else None)
a.set_xlabel('Model time');a.set_ylabel('Mean points');a.legend(frameon=False,loc='lower right')
a.set_title('Growth follows the size limit',loc='left',weight='bold',color=navy)
for i,col,lab in [(1,teal,'Angular weight'),(0,'#a5b8c2','Equal weight')]:
    z=[r for r in y if r['power']==str(i) and int(r['N'])>=9]
    heights=100*np.array([float(r['neck_prob']) for r in z])
    pos=np.arange(2)+.17*(1-2*i)
    b.bar(pos,heights,width=.33,color=col,label=lab)
    for k,h in zip(pos,heights):b.text(k,h+.5,f'{h:.1f}%',ha='center',color=navy,fontsize=10)
b.set_xticks([0,1],['9 points','10 points']);b.set_ylim(0,33);b.legend(loc='upper right',frameon=False,fontsize=9)
b.set_title('Meshes with a narrow neck',loc='left',weight='bold',color=navy)
b.set_yticks([0,10,20,30],['0','10%','20%','30%'])
fig.text(.055,.93,'Two checks on the independent mesh model',color=navy,weight='bold',fontsize=16)
fig.text(.055,.056,'Left   Reversible evolution from eight points. Dotted centres show the no-angle control.',fontsize=9,color=navy)
fig.text(.055,.016,'Right   Separate fixed-size count, one copy per distinct mesh. A neck is a missing tetrahedron with all four faces present.',fontsize=9,color=navy)
fig.subplots_adjust(top=.8,left=.09,right=.97,wspace=.25,bottom=.23)
with open('screen.png','xb') as f:fig.savefig(f,dpi=130)
