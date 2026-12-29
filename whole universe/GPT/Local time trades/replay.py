from hop_run import *
def one(s):
 t=512;sw=2000;seed=7849
 stem=f'h{t}_{s}_{sw}_1_{seed}'
 inp=Path('../Time circle moves')/f'old512_{s}_4000_r12_4000.txt'
 cmd=[str(Path('tracer.exe').resolve()),str(t),str(s),str(seed+s*701),str(sw),'1',f'r{s}',str(inp)]
 with open(f'r{s}.csv','x') as f:subprocess.run(cmd,stdout=f,check=True)
 for i in range(200,2001,200):
  assert Path(f'r{s}_{i}.txt').read_bytes()==Path(f'{stem}_{i}.txt').read_bytes()
 print('replicated',s,flush=True)
with ThreadPoolExecutor(3) as ex:list(ex.map(one,[0,3,6]))
