"""Place the kinetic metric at one site. Retain the same spatial action."""
from aligned import shifted
from native import Web
import numpy as np
from scipy.fft import fft,ifft,fftfreq

def translate(s,sign):
    n=len(s)
    p=np.exp(1j*sign*np.pi*fftfreq(n))
    if n%2==0:
        p[n//2]=1
    out=s.copy()
    for i,j in [(0,1),(0,2),(1,2)]:
        x=s[...,i,j]
        for m in (i,j):
            x=ifft(fft(x,axis=m)*p.reshape((1,)*m+(n,)+(1,)*(2-m)),axis=m).real
        out[...,i,j]=out[...,j,i]=x
    return out

class Collocated(Web):
    @staticmethod
    def edge_map(x,adj=False):
        return translate(shifted(x,True),1) if adj else shifted(translate(x,-1))
