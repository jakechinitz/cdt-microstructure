from contrast import *
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#cbd5df','text.color':'#132d44','xtick.color':'#455969','ytick.color':'#455969','axes.labelcolor':'#455969','font.size':10})
d=read('comparison.json');r=read('scale.json')
fig=plt.figure(figsize=(11.3,6.6),dpi=150)
s=fig.add_gridspec(2,2,left=.082,right=.96,bottom=.19,top=.76,hspace=.71,wspace=.25,width_ratios=[1.25,1])
colors=['#197a74','#365c9c','#bb641d','#932e51']
fig.text(.055,.922,'Stuttering leaves different traces in H3 and H4',weight='bold',fontsize=19)
fig.text(.055,.865,'260,000 target N41    /    Archived r = 3 histories    /    Four geometries per run for spatial distances',fontsize=10.5,color='#4a6174')
def style(a):
 a.set_axisbelow(True);a.tick_params(length=0,pad=6);a.grid(axis='y',lw=.6,color='#dce3e8')
for j,n in enumerate(['H3','H4']):
 a=fig.add_subplot(s[j,0]);style(a)
 x=d[n];pos=np.arange(8);dist=np.array(x['distance'])
 for u in dist:a.plot(pos,u,c=colors[j+2],alpha=.26,lw=1)
 a.plot(pos,dist.mean(0),c=colors[j+2],lw=2.5)
 for par in [1,-1]:
    m=np.array(x['parity'])==par
    a.scatter(pos[m],dist.mean(0)[m],s=40,edgecolors=colors[j+2],facecolors=(colors[j+2] if par==1 else 'white'),lw=1.7,zorder=5)
 a.set_ylim(.95,1.56);a.set_yticks([1,1.2,1.4]);a.set_xticks(pos,x['layers'])
 a.set_title(n+'    Mean distance within each layer',loc='left',weight='bold',fontsize=11,pad=11)
 a.set_xlabel('Layer number' if j else 'Filled circles mark the predicted high layers',fontsize=9)
a=fig.add_subplot(s[:,1]);style(a)
a.set_title('Gravity ratio estimates',loc='left',weight='bold',fontsize=11,pad=11)
a.axhspan(.8,1.25,facecolor='#ecf4f1');a.axhline(1,c='#628878',ls='--')
for j,n in enumerate(names[2:]):
 g=read(n+'/read.json')
 a.errorbar(j,g['R'],yerr=g['error'],fmt='o',color=colors[j],capsize=4,ms=8)
 a.text(j,g['R']+g['error']+.025,'%.3f'%g['R'],ha='center',weight='bold')
a.set_xlim(-.58,3.58);a.set_xticks(range(4),names[2:]);a.set_yticks([.8,.9,1.,1.1,1.2]);a.set_ylim(.72,1.30)
a.set_xlabel('All four fall outside the width rule',fontsize=9)
fig.text(.055,.089,'Distances count face crossings divided by the cube root of layer size. Fine lines show individual snapshots.',fontsize=9,color='#455969')
fig.text(.055,.046,'Shading shows the target range. Error bars reflect the fit procedure only. H3 also fails the drift check.',fontsize=9,color='#455969')
with open('scale_check.png','xb')as f:fig.savefig(f,format='png')
