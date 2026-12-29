from build import *
from concurrent.futures import ThreadPoolExecutor
import csv
names=['thin','spread','contactA','contactB']
def run(job):
    i,tag,mode,count,reps,seed=job
    name=names[i]+'_'+tag
    args=['./transfer.exe',name,base/(names[i]+'_on_3000'),seed+i,count,reps,mode]
    with open(name+'.csv','x') as out,open(name+'.log','x') as err:
        subprocess.run(list(map(str,args)),stdout=out,stderr=err,check=True)
    a=[r for r in csv.reader(open(name+'.csv')) if r[0]=='M']
    assert len(a)==count
    print(name,round(sum(float(x[4]) for x in a),3),[sum(int(t[j]) for t in a) for j in range(10,18)],flush=True)
def parallel(jobs):
    with ThreadPoolExecutor(2) as ex:list(ex.map(run,jobs))
if __name__=='__main__':
    if 'qa' in sys.argv:
        parallel([(i,'qa',-1,1,2500,284130) for i in range(4)])
    if 'cal' in sys.argv:
        parallel([(i,tag,m,2,r,284140) for i in range(4) for tag,m,r in [('cal',1,25000),('ref',0,10)]])
