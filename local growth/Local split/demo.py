"""Run the slow front with 27 equally spaced seeds, plus control probes."""
import subprocess
from metric_front import drive
from links import *
from active import validate,integrate
from replay import run
from front import packet
from conserve import adjusted
if __name__=='__main__':
    subprocess.run([sys.executable,'-B',str(base/'links.py')],check=True)
    out=output('compare')
    save(out/'checks.json',validate())
    fn=drive(delay=-3)/'results.json'
    if not json.loads(fn.read_text())['summary']['passed']:
        raise RuntimeError('Review geometry results before propagation')
    for op in [packet,adjusted]:
        save(out/(op.__name__+'.json'),run(fn,op))
    for i,(p,kind,mode,t) in enumerate([(4,'wave','local',0),(4,'packet','local',.5),
            (4,'packet','local',.75),(4,'packet','hold',.75),(6,'packet','local',.5),(6,'packet','hold',.5)]):
        save(out/f'case{i}.json',integrate(fn,p,kind=kind,release=mode,injection=t))
