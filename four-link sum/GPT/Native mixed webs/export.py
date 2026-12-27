from sampler import *
if __name__=='__main__':
    ref=next(g[1] for g in groups() if g[0]=='extended')
    test=ref.copy()
    for z in map(json.loads,open('transfers.jsonl')):
        if z['S']==[1,2,3,4] and z['source']==3.4:
            for s in orbit(z['S']):test[s]=z['stats']['cost'],ref[s][1]
    n=0
    with open('moves.csv','x',newline='') as f:
        W=csv.writer(f);W.writerow(['from','to','rank_added','source_orbit','target_orbit','deltaC','deltaC_second_filling'])
        for s in ref:
            for y in kids(s):
                if y not in ref:continue
                W.writerow(['.'.join(map(str,s)) or '-','.'.join(map(str,y)),next(iter(set(y)-set(s))),ref[s][1],ref[y][1],ref[y][0]-ref[s][0],test[y][0]-test[s][0]])
                n+=1
    assert n==104
    print(n)
