from experiments import *
def prepare():
 base=Path('run_local.c').read_text()
 with open('run_hop.c','x') as f:f.write(base.replace('trade.h','hop.h').replace('count+=local_step()', 'count+=hop_step()'))
def launch(args):
 t,s,sw,m,seed=args
 stem=f'h{t}_{s}_{sw}_{m}_{seed}'
 inp=Path('../Time circle moves')/f'old512_{s}_4000_r12_4000.txt' if t==512 else src(t,s)
 cmd=[str(Path('run_hop.exe').resolve()),str(t),str(s),str(seed+s*701),str(sw),str(m),stem,str(inp)]
 start=time.monotonic()
 with open(stem+'.csv','x') as f:subprocess.run(cmd,stdout=f,check=True)
 print(stem,round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:prepare()
 else:
  t,sw,seed=map(int,sys.argv[1:])
  with ThreadPoolExecutor(3) as ex:list(ex.map(launch,[(t,s,sw,m,seed) for m in (1,0) for s in (0,3,6)]))
