from score import *
def singles(a):
    data=read(a/'anonymous.json')['output']
    ref=np.array(data['ref.npz']['P'])[:,0]
    c=np.cos(np.arange(-3,3)*np.pi/3)
    return [c@((np.array(data[f'v{j:02}.npz']['P'])[:,0]-ref)/ref[:,2:])/3 for j in range(16)]
def nearest(x,T):
    pred=int(np.argmin(np.linalg.norm(T-x,axis=1)))
    return pred
def report():
    classes=['+plus','-plus','+cross','-cross','+trace','-trace','sham']
    dirs=[work/f'copy_{i}_{k}' for k in times for i in (0,1)]
    D=np.mean([obtain(a)['time_FEM'][:3] for a in dirs[:2]],axis=0)
    template=np.vstack([np.stack((D,-D),axis=1).reshape(6,3),np.zeros(3)])
    print('templates',np.round(template*1.e5,2))
    totals={}
    for paired in [False,True]:
        cm=np.zeros((7,7),int)
        raw=[]
        for a in dirs[2:]:
            y=singles(a)
            predictions=[nearest(x,template) for x in y]
            labels=read(a/'key.json')['labels']
            for j,(phase,name,file_sign) in enumerate(labels):
                if phase!='time':continue
                cls=classes.index(('+' if file_sign==-1 else '-')+name) if name!='sham' else 6
                if paired:
                    k=labels.index([phase,name,-file_sign])
                    pc=nearest((y[j]-y[k])/2,template)
                else:pc=predictions[j]
                cm[cls,pc]+=1
                raw.append([a.name,j,cls,pc])
        summary={'exact':np.trace(cm[:4,:4]),'family':cm[:2,:2].sum()+cm[2:4,2:4].sum(),'false_trace':cm[4:6,:4].sum(),'false_sham':cm[6,:4].sum()}
        print(paired,summary,cm,sep='\n')
        totals['paired' if paired else 'single']=dict(cm=cm,answers=raw,summary=summary)
    out=work/'identification.json'
    r=(json.dumps(dict(templates=template,classes=classes,results=totals),indent=1,default=lambda x:x.tolist())+'\n').encode()
    if out.exists():assert out.read_bytes()==r
    else:
        with out.open('xb') as f:f.write(r)
if __name__=='__main__':report()
