"""Flat-space symbol from exact first variations, evaluated for the actual edge map."""
from itertools import combinations_with_replacement
import numpy as np
from native import Web, lift, EYE, AX, BARY, OPP, trace, ext, sym

IJ = list(combinations_with_replacement(AX,2))
BASIS = 2*sym(np.array([np.outer(EYE[i],EYE[j])/(1+(i==j)) for i,j in IJ]))
def pack(x):
    return np.stack([x[...,i,j] for i,j in IJ],axis=-1)

def hessian(w,h,ledger=False):
    # dx=1, flat point, Lambda=0. Differentiate the inverse Gram expression.
    base = w.edge_map(np.broadcast_to(EYE,h.shape))
    a = base.ravel()[w.ids]
    b = w.edge_map(h).ravel()[w.ids]
    def gram(y):
        u,v,z,p,q,r = y.T
        return np.stack((u,(u+v-p)/2,(u+z-q)/2,(u+v-p)/2,v,
                         (v+z-r)/2,(u+z-q)/2,(v+z-r)/2,z),axis=1).reshape(-1,3,3)
    G = np.linalg.inv(gram(a))
    U = BARY@G@BARY.T
    W = -BARY@G@gram(b)@G@BARY.T
    i,j = OPP
    s = np.sqrt(U[:,i,i]*U[:,j,j])
    c = -U[:,i,j]/s
    dc = -W[:,i,j]/s-c/2*(W[:,i,i]/U[:,i,i]+W[:,j,j]/U[:,j,j])
    dd = np.bincount(w.ids.ravel(),(dc/np.sqrt(1-c*c)).ravel()).reshape(w.shape+(7,))
    if ledger:
        from native import DIRECTIONS
        x=np.sqrt(base)*dd/2
        return x.sum(axis=-1)+sum(np.roll(x[...,i],tuple(-d),axis=AX) for i,d in enumerate(DIRECTIONS))
    f = w.edge_map(2*dd/np.sqrt(base),True)
    return f-ext(trace(f)/2)*EYE

def stencil(web=Web,ledger=False):
    # Double-check compact support before evaluating the symbol at arbitrary k.
    w = web(8,8)
    out = []
    for u in BASIS:
        z = np.zeros(w.shape+(3,3))
        z[0,0,0] = u
        out.append(hessian(w,z,True)[...,None] if ledger else pack(hessian(w,z)))
    arr = np.stack(out,axis=-1)
    offsets = np.rint(np.fft.fftfreq(w.n)*w.n).astype(int)
    coords = np.stack(np.meshgrid(offsets,offsets,offsets,indexing='ij'),axis=-1)
    keep = np.max(abs(arr),axis=(-1,-2))>1e-12
    if abs(coords[keep]).max()>=4:
        raise ValueError('stencil wraps')
    return coords[keep],arr[keep]

def symbol(t,k):
    coords,arr=t
    return (np.exp(-1j*(np.asarray(k)@coords.T))@arr.reshape(len(arr),36)).reshape(-1,6,6)

def survey():
    t = stencil()
    # Use open Nyquist faces only once.
    k = np.stack(np.meshgrid(*([2*np.pi*np.fft.fftfreq(16)]*3),indexing='ij'),axis=-1).reshape(-1,3)[1:]
    M = symbol(t,k)
    values,vectors = np.linalg.eig(M)
    rates = np.sqrt(values.astype(complex)).real
    i,j = np.unravel_index(np.argmax(rates),rates.shape)
    D = 1-np.exp(-1j*k)
    gauge = pack(2*sym(D[:,None,:,None]*EYE[None,:,None,:])).swapaxes(-1,-2)
    mode = np.einsum('i,ijk->jk',vectors[i,:,j],BASIS)
    # Momentum from the adjoint of the exact infinitesimal gauge displacement
    p = mode-np.trace(mode)*EYE
    m = np.linalg.norm(D[i].conj()@p)/(np.linalg.norm(p)*np.linalg.norm(D[i]))
    rows=[]
    for direction in [(1,0,0),(1,1,0),(1,-1,1),(1,1,1),(2,1,-3)]:
        for n in (16,32,64):
            q = 2*np.pi/n*np.array(direction)/np.linalg.norm(direction)
            a = symbol(t,q)[0]
            eig = np.linalg.eigvals(a)
            speeds = np.sqrt(-eig[np.argsort(abs(eig))[-2:]].astype(complex))/np.linalg.norm(q)
            rows.append(dict(direction=direction,samples=n,error=max(abs(speeds-1))))
    return dict(modes=len(k),gauge_error=np.max(abs(M@gauge)),
                growth=rates[i,j],worst_k_pi=k[i]/np.pi,eigenvalue=[values[i,j].real,values[i,j].imag],
                momentum_fraction=m,worst_mode_real=mode.real,worst_mode_imag=mode.imag,
                max32=max(r['error'] for r in rows if r['samples']==32),
                improving=all(rows[l]['error']>rows[l+1]['error']>rows[l+2]['error'] for l in range(0,len(rows),3)),
                dispersion=rows)
if __name__=='__main__':
    for key,val in survey().items():
        print(key,val)
