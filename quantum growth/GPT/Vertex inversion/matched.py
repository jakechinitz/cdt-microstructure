from ring import *
with open('matched.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow('cut c diagonal gt V probability rough uniform fraction'.split())
    for N in (32,52):
        data=build(N)
        for mode in ('fixed','divergence'):
            test(data,1,mode,N,w);f.flush()
