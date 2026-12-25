#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
using namespace std; typedef unsigned char u8;
struct S{int F;u8 ty[24];u8 tw[144];};
static int K,FM;
static void cell(u8 t[4][6]){ // twin darts of a single cage
  int f[4][3];for(int r=0;r<4;r++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){if(a==b||a==c||b==c||a==r||b==r||c==r)continue;int p[4]={r,a,b,c},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v%2==0&&a<b&&a<c){f[r][0]=a;f[r][1]=b;f[r][2]=c;}}
  // vertex ids: T_i=i, M_ij=4+..
  static const int M[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};int v[4][6];for(int r=0;r<4;r++)for(int k=0;k<3;k++){v[r][2*k]=f[r][k];v[r][2*k+1]=M[r][f[r][(k+2)%3]];}
  for(int r=0;r<4;r++)for(int i=0;i<6;i++){int ok=0;for(int q=0;q<4;q++)for(int j=0;j<6;j++)if(q!=r&&v[q][j]==v[r][(i+1)%6]&&v[q][(j+1)%6]==v[r][i]){t[r][i]=6*q+j;ok++;}if(ok!=1){puts("cell bug");exit(1);}}}
static u8 C[4][6];
static string code(const S&s,int*rt=0){string best;int F=s.F;for(int h=0;h<F;h++)for(int o=0;o<6;o+=2){int id[24],of[24],q[24],n=1;memset(id,-1,sizeof id);id[h]=0;of[0]=o;q[0]=h;string c;c.reserve(7*F);bool worse=false;int cmp=best.empty()?-1:0;
    for(int x=0;x<n&&!worse;x++){int g=q[x];auto put=[&](u8 z){if(cmp==0){u8 b=(u8)best[c.size()];if(z<b)cmp=-1;else if(z>b)worse=true;}c.push_back(z);};put(s.ty[g]);
      for(int i=0;i<6&&!worse;i++){int t=s.tw[6*g+(i+of[x])%6],g2=t/6,p=t%6;if(id[g2]<0){id[g2]=n;of[n]=p&~1;q[n++]=g2;}put(6*id[g2]+(p-of[id[g2]]+6)%6);}}
    if(!worse&&cmp<0){best=c;if(rt)*rt=6*h+o;}}return best;}
static S decode(const string&c){S s;s.F=c.size()/7;for(int g=0;g<s.F;g++){s.ty[g]=c[7*g];for(int i=0;i<6;i++)s.tw[6*g+i]=c[7*g+1+i];}return s;}
static S remove2(const S&s,int a,int b,int sh){ // glue hex a dart i to hex b dart (sh-i)
  int nx[24],n=0;S r;for(int g=0;g<s.F;g++){nx[g]=-1;if(g!=a&&g!=b){nx[g]=n;r.ty[n++]=s.ty[g];}}r.F=n;
  for(int g=0;g<s.F;g++)if(nx[g]>=0)for(int i=0;i<6;i++){int t=s.tw[6*g+i],cnt=0;while(t/6==a||t/6==b){int o=t/6==a?b:a;t=s.tw[6*o+(sh-t%6+12)%6];if(++cnt>20){puts("loop");exit(1);}}r.tw[6*nx[g]+i]=6*nx[t/6]+t%6;}return r;}
static int verts(const S&s,int*v){int n=0;for(int d=0;d<6*s.F;d++)v[d]=-1;for(int d=0;d<6*s.F;d++)if(v[d]<0){int x=d;do{v[x]=n;int t=s.tw[x];x=t/6*6+(t%6+1)%6;}while(x!=d);n++;}return n;}
static S attach(const S&s,int h){S r;r.F=s.F+4;memcpy(r.ty,s.ty,s.F);memcpy(r.tw,s.tw,6*s.F);for(int f=0;f<4;f++){r.ty[s.F+f]=!s.ty[h];for(int i=0;i<6;i++)r.tw[6*(s.F+f)+i]=6*s.F+C[f][i];}return remove2(r,h,s.F,0);}
struct Rec{unsigned ks;string par[2];int npar;int k0;};
int main(int ac,char**av){K=atoi(av[1]);FM=atoi(av[2]);cell(C);
  vector<unordered_map<string,pair<string,int>>> lev(K+1); // code -> parent,op
  S s;s.F=4;for(int f=0;f<4;f++){s.ty[f]=0;for(int i=0;i<6;i++)s.tw[6*f+i]=C[f][i];}int v[144];printf("one cell: outside faces 4, points %d (should be 10)\n",verts(s,v));
  lev[1][code(s)]={"",-1};for(int f=0;f<4;f++)s.ty[f]=1;lev[1][code(s)]={"",-1};
  long closed=0;
  for(int k=1;k<=K;k++){vector<string> st;for(auto&x:lev[k])st.push_back(x.first);
    for(size_t z=0;z<st.size();z++){S a=decode(st[z]);int nv=verts(a,v);if(nv!=2+2*a.F){puts("not a sphere");return 1;}
      for(int x=0;x<a.F;x++)for(int y=x+1;y<a.F;y++){if(a.ty[x]==a.ty[y])continue;bool adj=false;for(int i=0;i<6;i++)adj|=a.tw[6*x+i]/6==y;if(!adj)continue;
        // embedded hexagons
        bool emb=true;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)emb&=v[6*x+i]!=v[6*x+j]&&v[6*y+i]!=v[6*y+j];if(!emb)continue;
        int sv=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++)sv+=v[6*x+i]==v[6*y+j];
        for(int sh=0;sh<6;sh+=2){int e=0,st0=0;bool fx[6];for(int i=0;i<6;i++){fx[i]=a.tw[6*x+i]==6*y+(sh-i+6)%6;e+=fx[i];}for(int i=0;i<6;i++)st0+=fx[i]&&!fx[(i+5)%6];
          if(e==6&&a.F==2){if(!closed++)printf("closed ball-free sphere web S3 first at %d cells\n",k);continue;}
          if(e==0||st0!=1||sv!=e+1)continue;S b=remove2(a,x,y,sh);string c=code(b);if(!lev[k].count(c)){lev[k][c]={st[z],1};st.push_back(c);}}}
      if(k<K&&a.F+2<=FM)for(int h=0;h<a.F;h++){string c=code(attach(a,h));if(!lev[k+1].count(c))lev[k+1][c]={st[z],0};}}
    int mf=99;int cnt[30]={0};for(auto&x:lev[k]){int F=x.first.size()/7;mf=min(mf,F);cnt[F]++;}
    printf("k=%d surfaces %zu smallest outside %d |",k,lev[k].size(),mf);for(int f=2;f<=FM;f+=2)printf(" F%d:%d",f,cnt[f]);puts("");
    for(int d=2;d<k;d+=2){int by[30]={0};long m=0;for(auto&x:lev[k])if(lev[k-d].count(x.first)){m++;by[x.first.size()/7]++;}if(m){printf("   same outside with %d and %d cells: %ld surfaces |",k-d,k,m);for(int f=2;f<=FM;f+=2)if(by[f])printf(" F%d:%d",f,by[f]);puts("");}}
    fflush(stdout);}
}
