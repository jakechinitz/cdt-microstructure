"""Independent frozen-width check of the timing approximation in Local blocks."""
import numpy as np

def pulse(n):
    q=np.ones(n)/n
    return np.convolve(np.convolve(q,q),q)

def review(n,h):
    a=pulse(n)
    t=np.arange(len(a))/3
    C=3*np.correlate(a,a,'full')
    assert np.isclose(a.sum(),1.) and np.isclose(t@a,(n-1)/2)
    assert np.isclose(((t-t@a)**2)@a,(n*n-1)/36)
    w=(2*3*np.max(np.abs(np.diff(C))))**(-.5)
    K=a@np.exp(-h*t)
    assert np.isclose(K,np.mean(np.exp(-h*np.arange(n)/3))**3)
    approx=1/(1+.34*n*h)
    return [n,h,w/n,t@a,.34*n,C.max()*n, K,approx, (1/K-1)*n, (1/approx-1)*n]

if __name__=='__main__':
    print('n H w_fit/n mean_delay exp_mean nC0 K K_exp U U_exp')
    for args in [(50,.006),(90,.006),(110,.0045),(110,.006),(110,.0075),(140,.006)]:
        print(' '.join(f'{x:.6g}' for x in review(*args)))
    print('n T fraction exponential min_from_earlier_for_steady_end_counts')
    for n in (90,110,140):
        h=.006
        T=np.log((n+10)/(n-10))/h
        f=pulse(n)[:int(3*T)+1].sum()
        count=20+round(.34*n*h*(n+10))-round(.34*n*h*(n-10))
        print(n,T,f,1-np.exp(-T/(.34*n)),20-count*f)
