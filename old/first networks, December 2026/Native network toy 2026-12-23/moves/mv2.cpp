#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
using namespace std; typedef unsigned char u8;
struct S{int F;u8 ty[24];u8 tw[144];u8 ce[24],fa[24];int nc;unsigned adj[20];int ng;u8 gl[44][5];};
static int K,FM;
static void cell(u8 t[4][6]){ // twin darts of a single cage
  int f[4][3];for(int r=0;r<4;r++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){if(a==b||a==c||b==c||a==r||b==r||c==r)continue;int p[4]={r,a,b,c},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v%2==0&&a<b&&a<c){f[r][0]=a;f[r][1]=b;f[r][2]=c;}}
  // vertex ids: T_i=i, M_ij=4+..
  static const int M[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};int v[4][6];for(int r=0;r<4;r++)for(int k=0;k<3;k++){v[r][2*k]=f[r][k];v[r][2*k+1]=M[r][f[r][(k+2)%3]];}
  for(int r=0;r<4;r++)for(int i=0;i<6;i++){int ok=0;for(int q=0;q<4;q++)for(int j=0;j<6;j++)if(q!=r&&v[q][j]==v[r][(i+1)%6]&&v[q][(j+1)%6]==v[r][i]){t[r][i]=6*q+j;ok++;}if(ok!=1){puts("cell bug");exit(1);}}for(int r=0;r<4;r++){printf("FACE %d",r);for(int i=0;i<6;i++)printf(" %d",v[r][i]);puts("");}}
static u8 C[4][6];
static int DN=1;
static string code(const S&s){string best;int F=s.F;for(int h=0;h<F;h++)for(int o=0;o<6;o+=2){int id[24],of[24],q[24],n=1;memset(id,-1,sizeof id);id[h]=0;of[0]=o;q[0]=h;string c;c.reserve(9*F);bool worse=false;int cmp=best.empty()?-1:0;
    auto put=[&](u8 z){if(cmp==0){u8 b=c.size()<best.size()?(u8)best[c.size()]:0;if(z<b)cmp=-1;else if(z>b)worse=true;}c.push_back(z);};
    for(int x=0;x<n&&!worse;x++){int g=q[x];put(s.ty[g]);
      for(int i=0;i<6&&!worse;i++){int t=s.tw[6*g+(i+of[x])%6],g2=t/6,p=t%6;if(id[g2]<0){id[g2]=n;of[n]=p&~1;q[n++]=g2;}put(6*id[g2]+(p-of[id[g2]]+6)%6);}}
    if(DN&&!worse){int nm[20],m=0,ow[20];memset(nm,-1,sizeof nm);for(int x=0;x<F&&!worse;x++){int e=s.ce[q[x]];if(nm[e]<0){ow[m]=e;nm[e]=m++;}put(nm[e]);}for(int i=0;i<m&&!worse;i++){unsigned w=0;for(int j=0;j<m;j++)if(s.adj[ow[i]]>>ow[j]&1)w|=1u<<j;put(w&255);put(w>>8&255);put(w>>16);}}
    if(!worse&&cmp<0)best=c;}return best;}
static S remove2(const S&s,int a,int b,int sh){ // glue hex a dart i to hex b dart (sh-i)
  int nx[24],n=0;S r=s;for(int g=0;g<s.F;g++){nx[g]=-1;if(g!=a&&g!=b){nx[g]=n;r.ty[n]=s.ty[g];r.ce[n]=s.ce[g];r.fa[n++]=s.fa[g];}}r.F=n;
  for(int g=0;g<s.F;g++)if(nx[g]>=0)for(int i=0;i<6;i++){int t=s.tw[6*g+i],cnt=0;while(t/6==a||t/6==b){int o=t/6==a?b:a;t=s.tw[6*o+(sh-t%6+12)%6];if(++cnt>20){puts("loop");exit(1);}}r.tw[6*nx[g]+i]=6*nx[t/6]+t%6;}{u8*z=r.gl[r.ng++];z[0]=s.ce[a];z[1]=s.fa[a];z[2]=s.ce[b];z[3]=s.fa[b];z[4]=(sh%6+6)%6;r.adj[s.ce[a]]|=1u<<s.ce[b];r.adj[s.ce[b]]|=1u<<s.ce[a];}return r;}
static int verts(const S&s,int*v){int n=0;for(int d=0;d<6*s.F;d++)v[d]=-1;for(int d=0;d<6*s.F;d++)if(v[d]<0){int x=d;do{v[x]=n;int t=s.tw[x];x=t/6*6+(t%6+1)%6;}while(x!=d);n++;}return n;}
static S attach(const S&s,int h){S r=s;r.F=s.F+4;r.adj[r.nc]=0;for(int f=0;f<4;f++){r.ty[s.F+f]=!s.ty[h];r.ce[s.F+f]=s.nc;r.fa[s.F+f]=f;for(int i=0;i<6;i++)r.tw[6*(s.F+f)+i]=6*s.F+C[f][i];}r.nc++;return remove2(r,h,s.F,0);}

static void show(const char*tag,const S&s){printf("BALL %s cells %d outside",tag,s.nc);for(int f=0;f<s.F;f++)printf(" %d:%d",s.ce[f],s.fa[f]);printf(" first %d glue",s.ty[0]);for(int i=0;i<s.ng;i++)printf(" %d,%d,%d,%d,%d",s.gl[i][0],s.gl[i][1],s.gl[i][2],s.gl[i][3],s.gl[i][4]);puts("");}
int main(int ac,char**av){K=atoi(av[1]);FM=atoi(av[2]);DN=atoi(av[3]);cell(C);static const int M[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};
  vector<vector<S>> L(K+1);vector<unordered_map<string,int>> id(K+1),su(K+1);
  auto add=[&](int k,const S&b){string c=code(b);if(id[k].count(c))return;id[k][c]=L[k].size();su[k].emplace(c.substr(0,7*b.F),L[k].size());L[k].push_back(b);};
  for(int t=0;t<2;t++){S s;memset(&s,0,sizeof s);s.F=4;s.nc=1;for(int f=0;f<4;f++){s.ty[f]=t;s.ce[f]=0;s.fa[f]=f;for(int i=0;i<6;i++)s.tw[6*f+i]=C[f][i];}add(1,s);}
  int v[144];
  for(int k=1;k<=K;k++){
    for(size_t z=0;z<L[k].size();z++){S a=L[k][z];int nv=verts(a,v);if(nv!=2+2*a.F){puts("not a sphere");return 1;}
      for(int x=0;x<a.F;x++)for(int y=0;y<a.F;y++){if(a.ty[x]!=0||a.ty[y]!=1)continue;if(DN&&(a.adj[a.ce[x]]>>a.ce[y]&1))continue;bool adj=false;for(int i=0;i<6;i++)adj|=a.tw[6*x+i]/6==y;if(!adj)continue;
        bool emb=true;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)emb&=v[6*x+i]!=v[6*x+j]&&v[6*y+i]!=v[6*y+j];if(!emb)continue;
        int sv=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++)sv+=v[6*x+i]==v[6*y+j];
        for(int sh=0;sh<6;sh+=2){int e=0,st0=0;bool fx[6];for(int i=0;i<6;i++){fx[i]=a.tw[6*x+i]==6*y+(sh-i+6)%6;e+=fx[i];}for(int i=0;i<6;i++)st0+=fx[i]&&!fx[(i+5)%6];
          if(e==0||e==6||st0!=1||sv!=e+1)continue;add(k,remove2(a,x,y,sh));}}
      if(k<K&&a.F+2<=FM)for(int h=0;h<a.F;h++)add(k+1,attach(a,h));}
    int cnt[30]={0};for(auto&x:su[k])cnt[x.first.size()/7]++;
    printf("k=%d balls %zu surfaces %zu |",k,L[k].size(),su[k].size());for(int f=2;f<=FM;f+=2)printf(" F%d:%d",f,cnt[f]);puts("");
    for(int d=2;d<k;d+=2){int by[30]={0},ex[30];long m=0;for(auto&x:su[k]){auto it=su[k-d].find(x.first);if(it!=su[k-d].end()){int f=x.first.size()/7;if(!by[f]++&&m<4){show("small",L[k-d][it->second]);show("large",L[k][x.second]);}m++;}}if(m){printf("   MATCH %d<->%d cells: %ld surfaces |",k-d,k,m);for(int f=2;f<=FM;f+=2)if(by[f])printf(" F%d:%d",f,by[f]);puts("");}}
    int np=0;for(auto&x:su[k])if(x.first.size()==14&&np++<400)show("pillow",L[k][x.second]);
    if(k>1)vector<S>().swap(k>2&&0?L[k-2]:*new vector<S>);fflush(stdout);}
}
