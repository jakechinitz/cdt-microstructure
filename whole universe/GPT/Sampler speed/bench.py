from compare import *
for env in ('KK','DD','LL'):os.environ.pop(env,None)
for k in (10,20):
 label='fast'+str(k)
 if not Path(label+'/test.exe').exists():build(sys.argv[1],label,k,False,True)
 for m,shape in enumerate(('even','hump')):
  key=shape+'4096x'+str(k)
  compare(label,key,100,flip=bool((m+(k==20))%2))
