"""Matched control for the subsequent seed 1204 run."""
from lean import *
if __name__=='__main__':
    o=result('matched')
    eng.prepare=slim
    for rule in ['threshold','seed']:
        save(o/(rule+'.json'),test(45,1204,rule,(24,3,5),[1,-1,0],ridge=.03,fast=True))
