import subprocess,concurrent.futures as cf
def task(x):
    target,n,s=x
    root=f'../Fixed time geometry/u{target}_{s}_{n}_0_{n}'
    return subprocess.check_output(['./probe.exe',root,str(target),f'test{target}_{s}'],text=True).strip()
if __name__=='__main__':
    with cf.ThreadPoolExecutor(3) as ex,open('census.csv','x') as f:
        print('stem,up,up_change,up_abs,down,down_change,down_abs,marked,mark_change,mark_abs,single,multiple',file=f)
        for r in ex.map(task,[(t,n,s) for t,n in [(512,6000),(1024,4000),(2048,1200)] for s in ['thin','warm','spread']]):
            print(r,flush=True);print(r,file=f,flush=True)
