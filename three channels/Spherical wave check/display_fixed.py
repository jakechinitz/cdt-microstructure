from noise import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def main():
    read=lambda f:json.loads((here/f).read_bytes())
    a=read('holdout.json')
    b=read('fixed.json')
    gain=b[0]['fit']['gain']
    H=np.array(a['plus']['H'])
    y=gain*(H-np.roll(H,-1,0)-np.roll(H,-1,1)+np.roll(np.roll(H,-1,0),-1,1))
    obs=np.array(a['plus']['B'])[0]
    dummy=np.array(a['dummy']['B'])[0]
    pair=np.array(a['paired']['B'])[0]
    for label,r in [('read',obs),('constant',dummy),('2pi times constant',2*np.pi*dummy),('angle contribution',obs-2*np.pi*dummy),('paired',pair)]:
        print(label,'gain vs input',np.sum(r*y)/np.sum(y*y),'residual',la.norm(r-y)/la.norm(y),'RMS ratio',la.norm(r)/la.norm(y))
    print('weak rms',la.norm(y)/10)
    assert np.max(abs(pair-y))<1e-10
    fig,ax=plt.subplots(1,3,figsize=(11,4.65))
    fig.subplots_adjust(left=.062,right=.975,wspace=.15,top=.78,bottom=.22)
    hi=max(abs(y).max(),abs(obs).max())
    for j,(x,d,title) in enumerate(zip(ax,[y,obs,dummy],['Expected from shear','Measured from bends','Constant-angle control'])):
        im=x.imshow(d,cmap='RdBu_r',vmin=-hi,vmax=hi,origin='lower',interpolation='nearest')
        x.set_title(title,fontsize=12,pad=9)
        x.set_xlabel('Time bin')
        if j==0:x.set_ylabel('Position along z')
        x.set_xticks([0,3,6,9]);x.set_yticks([0,3,6,9])
        for spine in x.spines.values():spine.set_visible(False)
    fig.text(.05,.925,'Reading a planted shear with fixed edge lengths',fontsize=17,weight='bold')
    fig.text(.05,.865,'Same scale across all three panels  |  One 144,000-simplex test web  |  Opposite colors indicate opposite signs',fontsize=10,color='#465566')
    bar=fig.colorbar(im,cax=fig.add_axes([.32,.07,.38,.023]),orientation='horizontal',ticks=[-.04,-.02,0,.02,.04])
    bar.ax.tick_params(labelsize=8)
    out=here/'Fixed_readout.png'
    if not out.exists():fig.savefig(out,dpi=140)
if __name__=='__main__':
    job=guard.limit()
    main()
