from engine import *
if __name__=='__main__':
    out=result('extra')
    for i,(axis,settings) in enumerate([([1,1,1],(24,3,5)),([1,1,0],(24,3,5)),([1,-1,0],(24,5,5)),([1,-1,0],(24,3,2))]):
        save(out/f'e{i}.json',test(27,1201,'threshold',settings,axis,fast=True))
