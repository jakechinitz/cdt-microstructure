"""Admit the band on the same family's flat crossing. Only old instantaneous
seam data are assigned. Run both formulations and a no-insertion twin."""
from extrude import *
if __name__=='__main__':
    for n in (448,896,1792,3584):
        rows=pair(n,'metric',True)+pair(n,'angles',True)
        write(here/f'matched{n}.csv',rows)
    for n in (896,3584):
        write(here/f'volume_check{n}.csv',one(n,'refine',trace=False))
