#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;typedef double R;const int W=8;
const R q3=1/sqrt(3.);const R N3[4][3]={{q3,q3,q3},{q3,-q3,-q3},{-q3,q3,-q3},{-q3,-q3,q3}};
int n;struct B{int p[3],t;};static inline int md(int a,int m){a%=m;return a<0?a+m:a;}
int RELAX=0;
struct Web{int TM,NV;vector<int> st[4],bk[4];vector<R> W4[4][4];vector<R> h[4],g,len[16];vector<R> an,ar;
 int step(int v,int f){int z=v%n,y=v/n%n,x=v/n/n%n,t=v/n/n/n;if(f==0)x=(x+1)%n;if(f==1)y=(y+1)%n;if(f==2)z=(z+1)%n;return ((( t+1)*n+x)*n+y)*n+z;}
 vector<int> to[16];
 R cost(const vector<B>&bs,int m,int tm){TM=tm;int n3=n*n*n;NV=n3*(TM+5+4);
  for(int f=0;f<4;f++){if((int)st[f].size()<NV){st[f].resize(NV);for(int v=0;v<NV;v++)st[f][v]=step(v,f);}h[f].assign(NV,0);}
  for(int f=0;f<4;f++)if((int)bk[f].size()<NV){bk[f].assign(NV,-1);for(int v=0;v<NV;v++)if(st[f][v]<NV)bk[f][st[f][v]]=v;}
  for(int v=0;v<NV;v++){int z=v%n,y=v/n%n,x=v/n/n%n,t=v/n3;for(auto&b:bs){int s=t-b.t;if(s<0)continue;int d[4]={md(x-b.p[0],n),md(y-b.p[1],n),md(z-b.p[2],n),0};d[3]=md(s-d[0]-d[1]-d[2],n);if(d[0]+d[1]+d[2]+d[3]<=s)for(int j=0;j<4;j++)if(!d[j])h[j][v]+=1;}}
  g.resize(NV);for(int j=0;j<4;j++)for(int q=0;q<m;q++)for(int f=0;f<4;f++){for(int v=0;v<NV;v++){int u=st[f][v],w=bk[f][v];g[v]=.5*h[j][v]+.25*(u<NV?h[j][u]:h[j][v])+.25*(w>=0?h[j][w]:h[j][v]);}h[j].swap(g);}
  for(int f=0;f<4;f++)for(int d=0;d<4;d++){W4[f][d].resize(NV);R e=d<3?N3[f][d]:1/3.;for(int v=0;v<NV;v++)W4[f][d][v]=e*(1+h[f][v]);}
  if(RELAX){int lo=n3*2,hi=NV-n3*2;vector<R> x(NV),r(NV),p(NV),Ap(NV);for(int d=0;d<4;d++){fill(x.begin(),x.end(),0);fill(p.begin(),p.end(),0);R rr=0;for(int v=lo;v<hi;v++){R b=0;for(int f=0;f<4;f++)b+=W4[f][d][v]-W4[f][d][bk[f][v]];r[v]=b;p[v]=b;rr+=b*b;}
    for(int it=0;it<200&&rr>1e-18;it++){R pa=0;for(int v=lo;v<hi;v++){R q=8*p[v];for(int f=0;f<4;f++)q-=p[st[f][v]]+p[bk[f][v]];Ap[v]=q;pa+=q*p[v];}R al=rr/pa,r2=0;for(int v=lo;v<hi;v++){x[v]+=al*p[v];r[v]-=al*Ap[v];r2+=r[v]*r[v];}R be=r2/rr;rr=r2;for(int v=lo;v<hi;v++)p[v]=r[v]+be*p[v];}
    for(int f=0;f<4;f++)for(int v=0;v<NV;v++)if(st[f][v]<NV)W4[f][d][v]+=x[st[f][v]]-x[v];}}
  int V1=n3*TM;for(int S=0;S<16;S++){to[S].resize(V1+n3*0);for(int v=0;v<V1;v++){int u=v;for(int f=0;f<4;f++)if(S>>f&1)u=st[f][u];to[S][v]=u;}}
  // mean over chains: link f is used after subset P with weight |P|!(k-1-|P|)!/k!
  static const R F[5]={1,1,2,6,24};
  for(int S=1;S<16;S++){len[S].assign(V1,0);int k=__builtin_popcount(S);vector<R> X[4];for(auto&x:X)x.assign(V1,0);
   for(int f=0;f<4;f++)if(S>>f&1)for(int P=0;P<16;P++)if((P&S)==P&&!(P>>f&1)){R c=F[__builtin_popcount(P)]*F[k-1-__builtin_popcount(P)]/F[k];const int*T=to[P].data();const R*a0=W4[f][0].data(),*a1=W4[f][1].data(),*a2=W4[f][2].data(),*a3=W4[f][3].data();for(int v=0;v<V1;v++){int u=T[v];X[0][v]+=c*a0[u];X[1][v]+=c*a1[u];X[2][v]+=c*a2[u];X[3][v]+=c*a3[u];}}
   for(int v=0;v<V1;v++)len[S][v]=X[0][v]*X[0][v]+X[1][v]*X[1][v]+X[2][v]*X[2][v]+X[3][v]*X[3][v];}
  int V2=n3*(TM-4);an.assign((size_t)n3*TM*256,0);int bad=0;
  int o[4]={0,1,2,3};do{int M[5]={0};for(int i=0;i<4;i++)M[i+1]=M[i]|1<<o[i];
   for(int v0=0;v0<V2;v0+=W){int w=min(W,V2-v0);R l[5][5][W],G[4][8][W],U[5][5][W];
    for(int i=0;i<5;i++)for(int k=i+1;k<5;k++){const R*L=len[M[k]^M[i]].data();const int*T=to[M[i]].data();for(int q=0;q<W;q++){l[i][k][q]=l[k][i][q]=L[T[v0+(q<w?q:0)]];}}
    for(int i=0;i<4;i++)for(int k=0;k<4;k++)for(int q=0;q<W;q++){G[i][k][q]=(l[0][i+1][q]+l[0][k+1][q]-(i==k?0:l[i+1][k+1][q]))/2;G[i][k+4][q]=i==k;}
    for(int c=0;c<4;c++){R p[W];for(int q=0;q<W;q++){if(G[c][c][q]<=1e-9)bad++;p[q]=1/G[c][c][q];}for(int j=c;j<8;j++)for(int q=0;q<W;q++)G[c][j][q]*=p[q];
     for(int i=0;i<4;i++)if(i!=c){R e[W];for(int q=0;q<W;q++)e[q]=G[i][c][q];for(int j=c;j<8;j++)for(int q=0;q<W;q++)G[i][j][q]-=e[q]*G[c][j][q];}}
    for(int q=0;q<W;q++)U[0][0][q]=0;for(int i=0;i<4;i++){R s[W]={0};for(int k=0;k<4;k++)for(int q=0;q<W;q++){U[i+1][k+1][q]=G[i][k+4][q];s[q]-=G[i][k+4][q];}for(int q=0;q<W;q++){U[0][i+1][q]=U[i+1][0][q]=s[q];U[0][0][q]-=s[q];}}
    for(int i=0;i<5;i++)for(int k=i+1;k<5;k++){int r[3],z=0;for(int x=0;x<5;x++)if(x!=i&&x!=k)r[z++]=x;R c[W];
     for(int q=0;q<W;q++){R x=-U[i][k][q]/sqrt(U[i][i][q]*U[k][k][q]);x=x>1?1:x<-1?-1:x;c[q]=acos(x);}
     int kk=(M[r[1]]^M[r[0]])*16+(M[r[2]]^M[r[1]]);const int*T=to[M[r[0]]].data();for(int q=0;q<w;q++)an[(size_t)T[v0+q]*256+kk]+=c[q];}}
  }while(next_permutation(o,o+4));
  if(bad)return NAN;R S=0;int A=n3*4,E=n3*(TM-8);
  for(int a=1;a<16;a++)for(int b=1;b<16;b++)if(!(a&b)){const R*x=len[a].data(),*y=len[b].data(),*zz=len[a|b].data();const int*T=to[a].data();for(int v=A;v<E;v++){R p=x[v],q=y[T[v]],d=zz[v];S+=sqrt(max(0.,2*(p*q+q*d+d*p)-p*p-q*q-d*d))/4*(2*M_PI-an[(size_t)v*256+a*16+b]);}}
  return S;}};
int main(int c,char**a){n=atoi(a[1]);int m=atoi(a[2]);RELAX=c>3?atoi(a[3]):0;int sm=(int)ceil(4.5*sqrt(2.*m));int t0=10+sm,DM=3*n+(int)ceil(3.6*sqrt(2.*m)),far=3*n+12+sm;double w0=clock();
 struct J{int D,p,k;};vector<J> Q;for(int D=0;D<=DM;D++){map<vector<int>,pair<int,int>>C;for(int p=0;p<n*n*n;p++){int x=p%n,y=p/n%n,z=p/n/n;vector<int>k={x,y,z,md(D-x-y-z,n)};sort(k.begin(),k.end());auto&q=C[k];q.first++;q.second=p;}if(0){auto e=C.begin()->second;Q.push_back({D,e.second,n*n*n});}else for(auto&e:C)Q.push_back({D,e.second.second,e.second.first});}
 Web w1;R one=w1.cost({{{0,0,0},t0}},m,t0+far);vector<R> g(DM+1,0);
 #pragma omp parallel
 {Web w;vector<R> gg(DM+1,0);
 #pragma omp for schedule(dynamic,1)
 for(int i=(int)Q.size()-1;i>=0;i--){auto&j=Q[i];gg[j.D]+=j.k*(w.cost({{{0,0,0},t0},{{j.p%n,j.p/n%n,j.p/n/n},t0+j.D}},m,t0+j.D+far)-2*one)/(n*n*n);}
 #pragma omp critical
 for(int D=0;D<=DM;D++)g[D]+=gg[D];}
 R tot=0;for(int D=0;D<=DM;D++)tot+=(D?2:1)*(g[D]-g[DM])/3;
 printf("blur %.2f width %d relax %d | one birth %.3f | cross %.3f | over 6 n dL^3 %.4f | runs %zu | %.0fs of cpu\n",sqrt(m/2.),n,RELAX,one,tot,tot/(6*n*pow(1.4548,3)),Q.size(),(clock()-w0)/CLOCKS_PER_SEC);}
