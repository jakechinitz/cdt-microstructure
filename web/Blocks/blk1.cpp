#include <bits/stdc++.h>
using namespace std; typedef double R;
const R q3=1/sqrt(3.);const R N3[4][3]={{q3,q3,q3},{q3,-q3,-q3},{-q3,q3,-q3},{-q3,-q3,q3}};
int n,TM,one1=0;struct B{int p[3],t;R e;};
static inline int md(int a,int m){a%=m;return a<0?a+m:a;}
inline int id(int x,int y,int z,int t){return ((t*n+x)*n+y)*n+z;}
int stepv(int v,int f){int z=v%n,y=v/n%n,x=v/n/n%n,t=v/n/n/n;if(f==0)x=(x+1)%n;if(f==1)y=(y+1)%n;if(f==2)z=(z+1)%n;return id(x,y,z,t+1);}
bool inv4(R a[4][4],R o[4][4]){R m[4][8];for(int i=0;i<4;i++)for(int j=0;j<4;j++){m[i][j]=a[i][j];m[i][j+4]=i==j;}
 for(int c=0;c<4;c++){if(m[c][c]<=1e-9)return false;R p=1/m[c][c];for(int j=c;j<8;j++)m[c][j]*=p;for(int i=0;i<4;i++)if(i!=c){R g=m[i][c];if(g)for(int j=c;j<8;j++)m[i][j]-=g*m[c][j];}}
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)o[i][j]=m[i][j+4];return true;}
long badp;
// w[v][f] = scale of space part, tt[v][f] = scale of tick part
R action(const vector<array<R,4>>&w,const vector<array<R,4>>&tt){
 int NV=n*n*n*(TM+5);static vector<array<R,16>> len;len.assign(NV,{});
 vector<vector<int>> chains[1];
 for(int v=0;v<n*n*n*(TM);v++)for(int S=1;S<16;S++){int fs[4],k=0;for(int f=0;f<4;f++)if(S>>f&1)fs[k++]=f;R X[4]={0,0,0,0};int c=0;
  do{int u=v;for(int q=0;q<k;q++){int f=fs[q];for(int d=0;d<3;d++)X[d]+=w[u][f]*N3[f][d];X[3]+=tt[u][f]/3;u=stepv(u,f);}c++;}while(next_permutation(fs,fs+k));
  len[v][S]=(X[0]*X[0]+X[1]*X[1]+X[2]*X[2]+X[3]*X[3])/(R)(c*c);}
 static vector<R> an,ar;an.assign((size_t)NV*256,0);ar.assign((size_t)NV*256,0);
 for(int v=0;v<n*n*n*(TM-4);v++){int o[4]={0,1,2,3};do{int c[5],m[5];c[0]=v;m[0]=0;for(int i=0;i<4;i++){c[i+1]=stepv(c[i],o[i]);m[i+1]=m[i]|1<<o[i];}
   R l[5][5];for(int i=0;i<5;i++)for(int k=i+1;k<5;k++)l[i][k]=l[k][i]=len[c[i]][m[k]^m[i]];
   R g[4][4],h[4][4];for(int i=0;i<4;i++)for(int k=0;k<4;k++)g[i][k]=(l[0][i+1]+l[0][k+1]-(i==k?0:l[i+1][k+1]))/2;
   if(!inv4(g,h)){badp++;continue;}
   R U[5][5];U[0][0]=0;for(int i=0;i<4;i++){R s=0;for(int k=0;k<4;k++){U[i+1][k+1]=h[i][k];s-=h[i][k];}U[0][i+1]=U[i+1][0]=s;U[0][0]-=s;}
   for(int i=0;i<5;i++)for(int k=i+1;k<5;k++){int r[3],z=0;for(int x=0;x<5;x++)if(x!=i&&x!=k)r[z++]=x;
     size_t key=(size_t)c[r[0]]*256+(m[r[1]]^m[r[0]])*16+(m[r[2]]^m[r[1]]);
     R cs=-U[i][k]/sqrt(U[i][i]*U[k][k]);an[key]+=acos(max(-1.,min(1.,cs)));
     if(ar[key]==0){R a=l[r[0]][r[1]],b=l[r[1]][r[2]],d=l[r[0]][r[2]];ar[key]=sqrt(max(0.,2*(a*b+b*d+d*a)-a*a-b*b-d*d))/4;}}
  }while(next_permutation(o,o+4));}
 R S=0;for(int v=n*n*n*4;v<n*n*n*(TM-8);v++)for(int a=1;a<16;a++)for(int b=1;b<16;b++)if(!(a&b)){size_t k=(size_t)v*256+a*16+b;if(an[k]>0)S+=ar[k]*(2*M_PI-an[k]);}
 return S;}
bool in(int v,int j,const B&b){int z=v%n,y=v/n%n,x=v/n/n%n,t=v/n/n/n,s=t-b.t;if(s<0)return false;int d[4]={md(x-b.p[0],n),md(y-b.p[1],n),md(z-b.p[2],n),0};d[3]=md(s-d[0]-d[1]-d[2],n);if(d[j])return false;return d[0]+d[1]+d[2]+d[3]<=s;}
R births_old(vector<B> bs,bool ticks){int NV=n*n*n*(TM+5);vector<array<R,4>> w(NV),t(NV);for(int v=0;v<NV;v++)for(int j=0;j<4;j++){w[v][j]=t[v][j]=1;for(auto&b:bs)if(in(v,j,b)){w[v][j]+=b.e;if(ticks)t[v][j]+=b.e;}}return action(w,t);}

R births(vector<B> bs,int m){int NV=n*n*n*(TM+5+4*m);vector<array<R,4>> w(NV),h(NV),g(NV);
 for(int v=0;v<NV;v++)for(int j=0;j<4;j++){h[v][j]=0;for(auto&b:bs)if(in(v,j,b))h[v][j]+=1;}
 for(int f=0;f<4;f++){for(int v=0;v<NV;v++)for(int j=0;j<4;j++){R s=0;int u=v;for(int q=0;q<m;q++){s+=u<NV?h[u][j]:h[v][j];if(u<NV)u=stepv(u,f);}g[v][j]=s/m;}h=g;}
 for(int v=0;v<NV;v++)for(int j=0;j<4;j++)w[v][j]=1+h[v][j];return action(w,w);}
int main(int c,char**a){n=atoi(a[1]);int m=atoi(a[2]);one1=c>3;int t0=10+4*m,DM=3*n+4*(m-1);R tot=0;int far=3*n+12;
 TM=t0+far;R one=births({{{0,0,0},t0,1}},m);vector<R>g;
 for(int D=0;D<=DM;D++){TM=t0+D+far;map<vector<int>,pair<int,int>>C;for(int p=0;p<n*n*n;p++){int x=p%n,y=p/n%n,z=p/n/n;vector<int>k={x,y,z,md(D-x-y-z,n)};sort(k.begin(),k.end());auto&q=C[k];q.first++;q.second=p;}
  R s=0;for(auto&q:C){int p=q.second.second;if(one1){if(q.second.first*0+(&q!=&*C.begin()))continue;q.second.first=n*n*n;}s+=q.second.first*(births({{{0,0,0},t0,1},{{p%n,p/n%n,p/n/n},t0+D,1}},m)-2*one);}s/=n*n*n;g.push_back(s);}
 R base=g.back();for(size_t D=0;D<g.size();D++)tot+=(D?2:1)*(g[D]-base)/3; // base: second birth alone in the wider box
 R k=6*pow(1.4548,3)*(n+1);printf("weigh blocks: width %d block %d | one birth %.2f | cross %.2f known %.2f ratio %.3f | impossible pieces %ld | one birth in wider box minus narrower %.2f\n",n,m,one,tot,k,tot/k,badp,base);}
