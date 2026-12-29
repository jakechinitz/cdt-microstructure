from runs import *
def one(k):
    s=['thin','spread'][k];old=f'u2048_{s}';new=f'carry_{s}'
    t=Path(old+'.times').read_text().splitlines()[-1].split(',')[0]
    initial=old+'_'+t
    a=time.perf_counter()
    with open(new+'.csv','x') as x,open(new+'.times','x') as g:
        cmd=['./timed.exe',2048,-1,538001+113*k,60,6,10,new,1,initial]
        subprocess.run(list(map(str,cmd)),stdout=x,stderr=g,check=True)
    for ext in ('.wind','.txt'):assert Path(initial+ext).read_bytes()==Path(new+'_0'+ext).read_bytes()
    print(s,round(time.perf_counter()-a,1))
if __name__=='__main__':
    with ThreadPoolExecutor(2) as ex:list(ex.map(one,[0,1]))
