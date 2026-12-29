# volume per layer from saved frames, amplitude A of the hump, settling time. own code
import sys,numpy as np,ctypes,subprocess,os
SRC=r'''
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int cmp(const void*a,const void*b){return memcmp(a,b,8);}
typedef struct{unsigned long long k;int c,o;}F;
static int cf(const void*a,const void*b){const F*x=a,*y=b;return x->k<y->k?-1:x->k>y->k;}
// out: V[D],S[D],R[D]
int prof(const short*a,int n,int D,int*V,int*S,int*R){
 F*f=malloc(5*n*sizeof*f);int*nb=malloc(5*n*4),*cr=malloc(5*n*4),*h=malloc(n*4),*q=malloc(n*4);
 for(int c=0;c<n;c++){const short*p=a+15*c;int g[5][5]={{0}},m=5;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){g[i][j]=p[m];g[j][i]=-p[m++];}
  for(int o=0;o<5;o++){unsigned long long v[4];int id[4],k=0,sp=1,s=0;for(int i=0;i<5;i++)if(i!=o){id[k]=i;v[k++]=(unsigned short)p[i];}
   for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(g[id[i]][id[j]])sp=0;
   for(int i=0;i<4;i++)s+=g[id[i]][o];
   for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(v[j]<v[i]){unsigned long long t=v[i];v[i]=v[j];v[j]=t;}
   f[5*c+o]=(F){v[0]<<48|v[1]<<32|v[2]<<16|v[3],c,sp?(s>0?1:-1):0};}}
 qsort(f,5*n,sizeof*f,cf);int*d=calloc(n,4);
 for(int i=0;i<5*n;i+=2){if(f[i].k!=f[i+1].k||f[i].o!=-f[i+1].o){return 1;}
  int x=f[i].c,y=f[i+1].c;nb[5*x+d[x]]=y;cr[5*x+d[x]++]=f[i+1].o?f[i+1].o:0;nb[5*y+d[y]]=x;cr[5*y+d[y]++]=f[i].o;}
 for(int i=0;i<n;i++)h[i]=1<<30;h[0]=0;q[0]=0;int t=1;
 for(int i=0;i<t;i++)for(int j=0;j<5;j++){int y=nb[5*q[i]+j];if(h[y]==1<<30){h[y]=h[q[i]]+cr[5*q[i]+j];q[t++]=y;}}
 if(t!=n)return 2;
 memset(V,0,4*D);memset(S,0,4*D);memset(R,0,4*D);
 for(int c=0;c<n;c++){int l=((h[c]%D)+D)%D,k=0;for(int j=0;j<5;j++){k+=cr[5*c+j]!=0;if(cr[5*c+j]==1)S[l]++;
   int y=nb[5*c+j];if((h[c]+cr[5*c+j]-h[y])%D)return 3;}V[l]++;R[l]+=k==0?1:k==2?-1:k>2?-99:0;}
 free(f);free(nb);free(cr);free(h);free(q);free(d);return 0;}
'''
if not os.path.exists('/tmp/vol/p.so'):
    open('/tmp/vol/p.c','w').write(SRC);subprocess.run('gcc -O2 -shared -fPIC -w -o /tmp/vol/p.so /tmp/vol/p.c -lm',shell=True,check=True)
L=ctypes.CDLL('/tmp/vol/p.so')
def frames(f):
    b=open(f,'rb').read();o=0
    while o<len(b):
        i,n=np.frombuffer(b,'<i4',2,o);o+=8;yield int(i),np.frombuffer(b,'<i2',15*n,o).reshape(n,15).copy();o+=30*n
def prof(a,D=10):
    o=[(ctypes.c_int*D)() for _ in range(3)]
    r=L.prof(a.ctypes.data_as(ctypes.c_void_p),len(a),D,*o);assert r==0,r
    V,S,R=map(np.array,o)
    # crossing +1 leaves layer l upward: wall between l and l+1 ; identity V = S_l + S_(l-1) + R
    assert (V==S+np.roll(S,1)+R).all();return V,S,R
def amp(V):
    D=len(V);return abs((V*np.exp(2j*np.pi*np.arange(D)/D)).sum())/V.sum()
def act(x):
    x=np.asarray(x)-np.mean(x);n=len(x);v=x@x/n;t=1
    for k in range(1,n//2):
        r=(x[:-k]@x[k:])/n/v
        if r<.05:break
        t+=2*r
    return t
if __name__=='__main__':
    D=int(sys.argv[1])
    for f in sys.argv[2:]:
        s=[];A=[];sh=[]
        for i,a in frames(f):
            V,S,R=prof(a,D);s.append(i);A.append(amp(V));sh.append((R.sum())/V.sum())
        n=len(A);k=n//6;l=A[n//4:]
        print('%-14s sweeps %6d A by sixths'%(os.path.basename(f)[:-4],s[-1]),' '.join('%.2f'%np.mean(A[j*k:(j+1)*k]) for j in range(6)),'| mean %.3f sd %.3f settling %.0f sweeps'%(np.mean(l),np.std(l),act(l)*(s[1]-s[0])),flush=True)
