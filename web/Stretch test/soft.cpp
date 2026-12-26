#include <bits/stdc++.h>
using namespace std; typedef double R;
const R q3=1/sqrt(3.);const R N3[4][3]={{q3,q3,q3},{q3,-q3,-q3},{-q3,q3,-q3},{-q3,-q3,q3}};
int n,TM;struct B{int p[3],t;R e;};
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
R births(vector<B> bs,bool ticks){int NV=n*n*n*(TM+5);vector<array<R,4>> w(NV),t(NV);for(int v=0;v<NV;v++)for(int j=0;j<4;j++){w[v][j]=t[v][j]=1;for(auto&b:bs)if(in(v,j,b)){w[v][j]+=b.e;if(ticks)t[v][j]+=b.e;}}return action(w,t);}
int main(int c,char**a){n=atoi(a[2]);
 if(a[1][0]=='A'){R amp=atof(a[3]),wid=atof(a[4]);TM=(int)(8*wid)+24;int NV=n*n*n*(TM+5);vector<array<R,4>> w(NV),t(NV);R mid=TM/2.-2;auto f=[&](R x){return 1+amp*exp(-(x-mid)*(x-mid)/2/wid/wid);};
  for(int v=0;v<NV;v++)for(int j=0;j<4;j++){w[v][j]=f(v/n/n/n+.5);t[v][j]=1;}
  R S=action(w,t),I=0;for(R x=0;x<TM;x+=.01){R L=1.4548*n*f(x),d=1.4548*n*(f(x+.01)-f(x))/.01*3;I+=3*L*d*d*.01/3;}
  printf("even stretch n %d size %.3f slowness %.0f ticks: web %.5f known %.5f ratio %.3f bad %ld\n",n,amp,wid,S,I,S/I,badp);return 0;}
 R e=atof(a[3]);bool tk=atoi(a[4]);int sp=c>5?atoi(a[5]):1;int DM=3*n+1;TM=10+DM+4*n+14;
 R one=births({{{0,0,0},10,e}},tk);R b0=births({{{1,0,2%n},10+DM,e}},tk);R tot=0;vector<R> g;
 int cnt=0;for(int D=0;D<=DM;D++){TM=10+D+4*n+14;R s=0;int k=0;for(int p=0;p<n*n*n;p++){if(sp>1&&(p*7+D)%sp)continue;s+=births({{{0,0,0},10,e},{{p%n,p/n%n,p/n/n},10+D,e}},tk)-2*one;k++;}g.push_back(s/k);tot+=(D?2:1)*s/k/3;}
 R L=1.4548*(n+e),d=1.4548*e;printf("n %d e %.2f %s: one birth %.4f (moved %.4f) cross %.5f known %.5f ratio %.3f bad %ld | by gap/e^2:",n,e,tk?"space+ticks":"space only",one,b0,tot,6*L*d*d,tot/(6*L*d*d),badp);for(R x:g)printf(" %.2f",x/e/e);puts("");}
