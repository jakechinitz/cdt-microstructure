from moving import *
def wave(m,k0,T,ref,dt=.01):
    d,k=run(m,k0,T=T,dt=dt)
    x=(np.indices((m,)*3)+.5).reshape(3,-1).T/m
    q,p=start(x).reshape((2,m,m,m))
    rows=[]
    def flux(a,q):return -.5*(lap(a*q)+a*lap(q)-q*lap(a))
    for i,N in enumerate(k):
        a=N/k0
        if i:
            p+=.5*dt*flux(prev,q)
            q+=dt*p/prev**3
            p+=.5*dt*flux(prev,q)
        prev=a
        if i%round(.25/dt)==0:
            y=map_coordinates(ref[round(i*dt*4),2],x.T*ref.shape[-1],order=3,mode='grid-wrap').reshape(a.shape)
            rows.append(dict(t=i*dt,error=np.sqrt(np.sum(a**3*(q-y)**2)/np.sum(a**3*y*y)),sites=int(16*np.sum(N**3))))
    return dict(m=m,k0=k0,dt=dt,rows=rows)
if __name__=='__main__':
    o=dest('regional');ref=np.load(spec)['ref']
    for m,k in [(4,2),(4,3),(4,32),(6,8),(12,8),(12,32),(18,64),(24,64),(24,128)]:
        d=wave(m,k,3.,ref,.005 if m>=18 else .01)
        print(m,k,max(x['error'] for x in d['rows']),d['rows'][-1]['error'],flush=True);save(o/f'm{m}k{k}.json',d)
