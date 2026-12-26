from variation import *
with open('rough.csv','x',newline='') as file:
    w=csv.writer(file)
    w.writerow(['d','q_over_g','N','gt','mean_pair','roughness','relative','bound','slack','edge'])
    for d in [.1,.25,.5]:
        for q in [-2.,-1.98]:
            for N in [144,240]:
                t=np.linspace(0,4,41)
                m,r,z,h=pair(d,q,N,t,True)
                b=(2+(q+2)*(m-2))/(2*d*m)
                w.writerows(zip([d]*len(t),[q]*len(t),[N]*len(t),t,m,r,r/m,b,z,h))
                print(d,q,N,np.round([m[-1],r[-1],r[-1]/m[-1],b[-1],h[-1]],6),flush=True)
                file.flush()
