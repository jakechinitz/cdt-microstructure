import re
exec(open('/tmp/gr.py').read().split("if __name__=='__main__':")[0])
a=ex('ordinary3_Grown32k01/measurement/profiles.jsonl',(0,1),0,97000,'sweeps',200)
for j in(0,1):
    P=a[:,j];n=len(P)
    for nm,q in(('all',P),('first half',P[:n//2]),('second half',P[n//2:])):
        r=meas(q);print('web %d %s n=%d: w %.2f k1 %.4f R %.2f fit %.3f'%(j+1,nm,len(q),r[0],r[2],r[3],r[4]))
