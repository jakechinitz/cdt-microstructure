"""Post-hoc stress test. No change to main tests. Use stronger regularization."""
from impulse import *
if __name__=='__main__':
    o=result('stable')
    for rule in ['threshold','seed']:
        save(o/(rule+'.json'),evaluate(15,1201,rule,4.))
        d=test(27,1201,rule,(24,3,5),[1,0,0],ridge=4.,fast=True)
        save(o/(rule+'wave.json'),d)
