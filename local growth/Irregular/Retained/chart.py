from pathlib import Path
import json,datetime
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
p=Path(__file__).resolve().parent
d=p/'packet_20261226_123124_302032'
ink='#20344A';teal='#087970';blue='#456387';red='#AE4534'
fig=plt.figure(figsize=(10,6.3),facecolor='white')
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10})
fig.text(.05,.925,'Local geometry on a growing four-link network',fontsize=19,weight='bold')
fig.text(.05,.87,'Width 45   /   Four split stages   /   One 64-bit word per directed port per round',fontsize=11)
a=fig.add_axes([.065,.265,.488,.478])
a.set_title('Wave error at the end',weight='bold',loc='left',pad=14)
for spine in a.spines.values():spine.set_visible(False)
a.set_xlim(-4,6.3);a.set_ylim(-.55,5.65)
a.set_xticks([]);a.set_yticks([])
a.axvline(5,ls='--',c=red,lw=1)
a.text(5,5.48,'5% limit',ha='center',va='bottom',color=red)
for i,(tag,name) in enumerate([('th','Threshold 1204'),('freshth','Threshold 1206'),('se','Seeds 1204'),('freshse','Seeds 1206'),('x','X, threshold 1206'),('long','(1,1,1), threshold 1206')]):
    x=json.loads((d/(tag+'.json')).read_text())['rows'][-1]['error']*100
    y=5-i
    a.barh(y,x,height=.65,color=(teal if i<4 else blue) if x<5 else red)
    a.text(-3.99,y,name,va='center',size=9)
    a.text(x+.07,y,f'{x:.2f}%',va='center',weight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=.6))
fig.text(.065,.205,'First four rows use the short (1,−1,0) wave.',size=9)
fig.text(.6,.769,'Communication cost',weight='bold',fontsize=13)
fig.text(.6,.655,'1,041 / 1,050',fontsize=27,weight='bold',color=teal)
fig.text(.6,.605,'rounds used / allowance',size=10)
for i,(s,c) in enumerate([('Wave propagation',705),('Transfer and topology',216),('Geometry on new links',120)]):
    y=.506-i*.075
    fig.text(.6,y,s);fig.text(.94,y,str(c),ha='right',weight='bold')
fig.text(.6,.225,'9 rounds left',color=teal,weight='bold',size=12)
fig.text(.05,.108,'Isolated disturbance gain reached 2.14× at width 15. These wave tests use a supplied expansion history.',size=10)
fig.text(.05,.063,'The cost covers the scalar, split messages and local calibration. The metric solver and physical creation of cells remain separate.',size=9)
with (p/datetime.datetime.now().strftime('checks_%Y%m%d_%H%M%S.png')).open('xb') as f:fig.savefig(f,dpi=125,format='png')
