"""Run gates in this invocation even when past results are present."""
import sys
from model import qualify
from local import check_local,run
from stress import test,stress
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)==2 else 'demo'
    if mode not in ('gates','demo','stress','fine'):raise SystemExit('Choose gates, demo, stress or fine')
    qualify()
    check_local()
    if mode=='demo':
        run(15,1,3,10,67)
        run(15,1,0,10,67)
    if mode in ('stress','fine'):
        test()
        if mode=='fine':stress(19,.01,.051)
        else:stress(15,.01,.067)
