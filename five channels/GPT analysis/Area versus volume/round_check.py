"""Additional round-sphere diagnostic, conceived after observing small balanced cuts."""
from tables import d,root,np,pd
from scipy.optimize import brentq
def ball_area(n):
    f=(n//2)/n
    theta=brentq(lambda t:t-np.sin(t)*np.cos(t)-np.pi*f,0,np.pi)
    r=(n*np.sqrt(2)/12/(2*np.pi**2))**(1/3)
    return 4*np.pi*(r*np.sin(theta))**2
def add_y(y):
    y['round']=y.n.apply(ball_area)
    y['fraction']=y.A/y['round']
    y['needed']=1/y['fraction']
    return y
y=add_y(d[(d.type=='spectral')&d.regular].copy())
if __name__=='__main__':
    y.to_csv(root/'round.csv',index=False,mode='x')
    print(y.groupby(['size','slot'])[['fraction','needed']].agg(['min','median','max']).round(3))
    q=y[y['size']==32]
    print(q[['n','nf','A','round','fraction','needed','bound','tube3_3','ray_3']].agg(['min','median','max','mean']).round(3).to_string())
    print(q.groupby('slot')[['n','nf','A','round','fraction','needed','bound','tube3_3','ray_3']].median().round(3).to_string())
    print('600 control',108*np.sqrt(3)/4/ball_area(600))
    print('tube/ray',sum(q.tube3_3>q.ray_3))
