from filtering import *
import spike
if __name__=='__main__':
    spike.move=newmove
    o=out('filtered_spikes')
    for rule in ('threshold','seed'):
        for at in [4,3,1]:spike.probe(o,rule,at)
        spike.probe(o,rule,4,'p')
