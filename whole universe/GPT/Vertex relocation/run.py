import subprocess,sys,csv
from concurrent.futures import ThreadPoolExecutor
names=['thin','spread','contactA','contactB']
def job(z):
    i,mode=z
    stem=names[i]+'_'+tag+str(abs(mode))
    seed=(230071+117*i+(mode+1)*13)
    args=['./native.exe',stem,'../Replica exchange/'+names[i]+'_on_3000',seed,1 if mode<0 else 12,5000 if mode<0 else 200,mode]
    with open(stem+'.csv','x') as out,open(stem+'.log','x') as err:
        subprocess.run(list(map(str,args)),stdout=out,stderr=err,check=True)
    a=[r for r in csv.reader(open(stem+'.csv')) if r and r[0]=='M']
    assert len(a)==args[4]
    print(stem,round(sum(float(r[4]) for r in a),2),[sum(int(r[j]) for r in a) for j in range(10,18)],flush=True)
if __name__=='__main__':
    tag=sys.argv[1]
    with ThreadPoolExecutor(2) as ex:list(ex.map(job,[(i,m) for i in range(4) for m in ([-1] if tag.startswith('qa') else [i%2,1-i%2])]))
