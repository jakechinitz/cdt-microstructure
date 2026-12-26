from races import run,csv
with open('matched.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow('cap alpha initial gt volume probability imbalance'.split())
    for N in [200,312]:
        for alpha in [0.,1.]:
            run(N,alpha,0,5.,matched=w);f.flush()
