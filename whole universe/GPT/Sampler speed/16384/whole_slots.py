"""One-off validation sequencing within the four-worker limit. No production writes."""
import time,sys
from whole_final import *
from verify import previous
def available():
 return sum(previous(k,s,100000) is not None for k in (10,20) for s in ('even','hump'))
def finished(tag):
 return all((suite/(n+'_'+str(k)+tag)/'verified.json').exists() for k,n in cases)
if __name__=='__main__':
 mode=sys.argv[1]
 limit=time.monotonic()+2400
 while True:
  slots=available()-int(not finished('_guarded'))
  if mode=='expanded':slots-=int(not finished('_simple'))
  if slots>=1:break
  assert time.monotonic()<limit
  time.sleep(5)
 print('Available validation slot for',mode,flush=True)
 for k,n in cases:archive(k,n,{'reference':'simple','expanded':'whole'}[mode],True)
