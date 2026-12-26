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


static u8 VF[4][6];static const int MM[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};
static void perm(int fa,int fb,int sh,int*G){G[fa]=fb;for(int i=0;i<6;i+=2){int t=VF[fa][i],m=VF[fb][((sh-i+1)%6+6)%6];for(int z=0;z<4;z++)if(z!=fb&&MM[fb][z]==m)G[t]=z;}}
struct W{int n;signed char to[20][4],G[20][4][4],ty[20];};
static W web(const S&s,int t0){W w;w.n=s.nc;memset(w.to,-1,sizeof w.to);for(int i=0;i<s.ng;i++){const u8*g=s.gl[i];int H[4];perm(g[1],g[3],g[4],H);w.to[g[0]][g[1]]=g[2];w.to[g[2]][g[3]]=g[0];for(int x=0;x<4;x++){w.G[g[0]][g[1]][x]=H[x];w.G[g[2]][g[3]][H[x]]=x;}}
  memset(w.ty,-1,sizeof w.ty);w.ty[0]=t0;for(int r=0;r<w.n;r++)for(int c=0;c<w.n;c++)if(w.ty[c]>=0)for(int f=0;f<4;f++)if(w.to[c][f]>=0)w.ty[w.to[c][f]]=1-w.ty[c];return w;}
static string walk(const W&w,int c0,const int*fr0){int id[20],q[20],fr[20][4],n=1;memset(id,-1,sizeof id);id[c0]=0;q[0]=c0;for(int i=0;i<4;i++)fr[c0][i]=fr0[i];string s;for(int x=0;x<n;x++){int c=q[x];s.push_back(w.ty[c]);for(int k=0;k<4;k++){int f=fr[c][k],d=w.to[c][f];if(d<0){s.push_back(99);continue;}int im[4];for(int j=0;j<4;j++)im[j]=w.G[c][f][fr[c][j]];if(id[d]<0){id[d]=n;q[n++]=d;for(int j=0;j<4;j++)fr[d][j]=im[j];s.push_back(98);}else{s.push_back(id[d]);for(int j=0;j<3;j++){int z=0;while(fr[d][z]!=im[j])z++;s.push_back(z);}}}}return s;}
static string bcode(const S&s,int t0){W w=web(s,t0);string b;for(int h=0;h<s.F;h++)for(int o=0;o<6;o+=2){int f=s.fa[h],fr[4]={f,VF[f][o],VF[f][(o+2)%6],VF[f][(o+4)%6]};string c=walk(w,s.ce[h],fr);if(b.empty()||c<b)b=c;}return b;}
static string ccode(const W&w){string b;for(int c=0;c<w.n;c++){if(w.ty[c])continue;int p[4]={0,1,2,3};do{int v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v&1)continue;string x=walk(w,c,p);if(b.empty()||x<b)b=x;}while(next_permutation(p,p+4));}return b;}
static int loopsof(const W&w,int*len){static int seen[20*4*4*4];memset(seen,0,sizeof seen);int c=0;for(int c0=0;c0<w.n;c0++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int l=0;l<4;l++){if(a==b||a==l||b==l)continue;int x=c0,i=a,p=b,q=l,n=0;if(seen[((x*4+i)*4+p)*4+q])continue;while(!seen[((x*4+i)*4+p)*4+q]){seen[((x*4+i)*4+p)*4+q]=1;n++;int r=6-i-p-q;const signed char*G=w.G[x][r];int y=w.to[x][r],ni=G[r],np=G[i],nl=G[q];x=y;i=ni;p=np;q=nl;}c++;len[n<63?n:63]++;}return c/2;}
int main(int ac,char**av){K=atoi(av[1]);FM=atoi(av[2]);DN=1;cell(C);
  for(int r=0;r<4;r++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){if(a==b||a==c||b==c||a==r||b==r||c==r)continue;int p[4]={r,a,b,c},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v%2==0&&a<b&&a<c){int f[3]={a,b,c};for(int k=0;k<3;k++){VF[r][2*k]=f[k];VF[r][2*k+1]=MM[r][f[(k+2)%3]];}}}
  vector<S> cur;{S s;memset(&s,0,sizeof s);s.F=4;s.nc=1;for(int f=0;f<4;f++){s.ty[f]=0;s.ce[f]=0;s.fa[f]=f;for(int i=0;i<6;i++)s.tw[6*f+i]=C[f][i];}cur.push_back(s);for(int f=0;f<4;f++)s.ty[f]=1;cur.push_back(s);}
  int v[144];
  for(int k=1;k<=K;k++){vector<S> nxt;unordered_map<string,char> id,in;unordered_map<string,int> cl;int hist[200]={0},best=0;
    auto ty0=[&](const S&s){for(int h=0;h<s.F;h++){W w=web(s,0);return w.ty[s.ce[h]]==s.ty[h]?0:1;}return 0;};
    for(auto&s:cur)id[bcode(s,ty0(s))]=1;
    for(size_t z=0;z<cur.size();z++){S a=cur[z];verts(a,v);
      for(int x=0;x<a.F;x++)for(int y=0;y<a.F;y++){if(a.ty[x]!=0||a.ty[y]!=1)continue;if(a.adj[a.ce[x]]>>a.ce[y]&1)continue;bool ad=false;for(int i=0;i<6;i++)ad|=a.tw[6*x+i]/6==y;if(!ad)continue;
        bool emb=true;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)emb&=v[6*x+i]!=v[6*x+j]&&v[6*y+i]!=v[6*y+j];if(!emb)continue;int sv=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++)sv+=v[6*x+i]==v[6*y+j];
        for(int sh=0;sh<6;sh+=2){int e=0,s0=0;bool fx[6];for(int i=0;i<6;i++){fx[i]=a.tw[6*x+i]==6*y+(sh-i+6)%6;e+=fx[i];}for(int i=0;i<6;i++)s0+=fx[i]&&!fx[(i+5)%6];
          if(e==6&&a.F==2){S b=remove2(a,x,y,sh);W w=web(b,0);string c=ccode(w);W m=web(b,1);string c2=ccode(m);if(c2<c)c=c2;if(!cl.count(c)){int len[64]={0};int L=loopsof(w,len);cl[c]=L;hist[L]++;}continue;}
          if(e==0||e==6||s0!=1||sv!=e+1)continue;S b=remove2(a,x,y,sh);if(id.emplace(bcode(b,ty0(b)),1).second)cur.push_back(b);}}
      if(k<K&&a.F+2<=FM)for(int h=0;h<a.F;h++){S b=attach(a,h);if(in.emplace(bcode(b,ty0(b)),1).second)nxt.push_back(b);}}
    printf("k=%d balls %zu closed sphere webs %zu:",k,cur.size(),cl.size());for(int L=0;L<200;L++)if(hist[L])printf(" loops-2k=%+d:%d",L-2*k,hist[L]);puts("");fflush(stdout);cur.swap(nxt);}
}
