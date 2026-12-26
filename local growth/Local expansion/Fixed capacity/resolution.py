"""Post-hoc enlargement. Same 4³ mixed material regions. Check t=.25 and .5 for seven tiles."""
from moving import *
if __name__=='__main__':
    o=dest('larger');save(o/'mixed7.json',actual(4,7,.5,np.load(spec)['ref']))
