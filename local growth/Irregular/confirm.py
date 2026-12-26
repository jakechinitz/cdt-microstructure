"""Extra unseen width 45. Keep ridge 4, same short diagonal and 5 percent criterion, both release patterns, seed 1204."""
from lean import *
if __name__=='__main__':
    check()
    o=result('confirm')
    eng.prepare=slim
    for rule in ['threshold','seed']:
        save(o/(rule+'.json'),test(45,1204,rule,(24,3,5),[1,-1,0],ridge=4.,fast=True))
