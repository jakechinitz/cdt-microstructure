import os,csv
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));RUNS=os.path.join(ROOT,"runs")
def jobs():
    J=[]
    for sc in ("1","1.5"):
        for K in ("2","3"):
            for sd in (1,2):
                for st in ("flat","crumpled"): J.append(dict(name="K%s_scale%s_%s_seed%d"%(K,sc,st,sd),web=st+"138.txt",K=K,copies="100",ticks="60",scale=sc,seed=str(sd)))
    for K in ("2","3"):
        for st in ("flat","crumpled"): J.append(dict(name="big260_K%s_%s"%(K,st),web=st+"260.txt",K=K,copies="100",ticks="60",scale="1",seed="1"))
    for st in ("flat","crumpled"): J.append(dict(name="control_K0_%s"%st,web=st+"138.txt",K="0",copies="60",ticks="15",scale="1",seed="1"))
    return J
def rows(name):
    p=os.path.join(RUNS,name,"data.csv")
    if not os.path.exists(p): return []
    d={}
    try:
        for r in csv.DictReader(open(p)):
            try: d[float(r["tick"])]={k:float(v) for k,v in r.items()}
            except Exception: pass
    except OSError: pass
    return [d[k] for k in sorted(d)]
def done(name): return os.path.exists(os.path.join(RUNS,name,"DONE"))
def verdict(j):
    r=rows(j["name"])
    if not r: return "waiting",0.,None
    T=float(j["ticks"]);last=[x["loops_per_cell"] for x in r if x["tick"]>T-T/3];t=r[-1]["tick"]
    if not done(j["name"]): return "running",t,r[-1]["loops_per_cell"]
    m=sum(last)/len(last);return ("SMOOTH" if m>=1.90 else "CRUMPLED" if m<=1.75 else "BETWEEN"),t,m
def status():
    L=["SWAP TIMING runs. Flat space with one pocket is about 2.03 loops per cell. Crumpled is about 1.4 to 1.6.","","%-30s %-9s %7s of %-4s %s"%("run","state","tick","","loops/cell")]
    for j in jobs():
        v,t,m=verdict(j);L.append("%-30s %-9s %7.1f of %-4s %s"%(j["name"],v,t,j["ticks"],"" if m is None else "%.3f"%m))
    return "\n".join(L)+"\n"
if __name__=="__main__": print(status())
