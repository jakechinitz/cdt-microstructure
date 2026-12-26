from engine import *
if __name__=='__main__':
    out=result('fresh')
    for i in range(3):
        for rule in ['threshold','seed']:
            print(rule,1201+i,flush=True)
            r=test(27,1201+i,rule,(24,3,5),np.eye(3,dtype=int)[i].tolist(),fast=True)
            save(out/f'{rule}{i}.json',r)
    for tag,axis,settings in [('diagonal',[1,-1,0],(24,3,5)),('uncorrected',[1,0,0],(24,0,5))]:
        save(out/f'{tag}.json',test(27,1201,'threshold',settings,axis,fast=True))
