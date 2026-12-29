import sys
sys.path.append('../Volume transfer')
from launch_t import names,base,subprocess,ThreadPoolExecutor,csv
def trial(i):
    name=names[i]+'_'+tag
    args=['./pair.exe',name,base/(names[i]+'_on_3000'),seed+i,count,reps,mode]
    with open(name+'.csv','x') as out,open(name+'.log','x') as err:
        subprocess.run(list(map(str,args)),stdout=out,stderr=err,check=True)
    a=[r for r in csv.reader(open(name+'.csv')) if r and r[0]=='M']
    assert len(a)==count
    print(name,round(sum(float(x[4]) for x in a),3),[sum(int(t[j]) for t in a) for j in range(10,18)],flush=True)
if __name__=='__main__':
    tag=sys.argv[1]
    seed,count,reps,mode=map(int,sys.argv[2:])
    with ThreadPoolExecutor(2) as ex:list(ex.map(trial,range(4)))
