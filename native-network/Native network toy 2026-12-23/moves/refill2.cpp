#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
using namespace std; typedef unsigned char u8;
struct S{int F;u8 ty[24];u8 tw[144];u8 ce[24],fa[24];int nc;unsigned long long adj[44];int ng;u8 gl[60][5];};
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
    if(DN&&!worse){int nm[48],m=0,ow[48];memset(nm,-1,sizeof nm);for(int x=0;x<F&&!worse;x++){int e=s.ce[q[x]];if(nm[e]<0){ow[m]=e;nm[e]=m++;}put(nm[e]);}for(int i=0;i<m&&!worse;i++){unsigned w=0;for(int j=0;j<m;j++)if(s.adj[ow[i]]>>ow[j]&1)w|=1u<<j;put(w&255);put(w>>8&255);put(w>>16);}}
    if(!worse&&cmp<0)best=c;}return best;}
static S remove2(const S&s,int a,int b,int sh){ // glue hex a dart i to hex b dart (sh-i)
  int nx[24],n=0;S r=s;for(int g=0;g<s.F;g++){nx[g]=-1;if(g!=a&&g!=b){nx[g]=n;r.ty[n]=s.ty[g];r.ce[n]=s.ce[g];r.fa[n++]=s.fa[g];}}r.F=n;
  for(int g=0;g<s.F;g++)if(nx[g]>=0)for(int i=0;i<6;i++){int t=s.tw[6*g+i],cnt=0;while(t/6==a||t/6==b){int o=t/6==a?b:a;t=s.tw[6*o+(sh-t%6+12)%6];if(++cnt>20){puts("loop");exit(1);}}r.tw[6*nx[g]+i]=6*nx[t/6]+t%6;}{u8*z=r.gl[r.ng++];z[0]=s.ce[a];z[1]=s.fa[a];z[2]=s.ce[b];z[3]=s.fa[b];z[4]=(sh%6+6)%6;r.adj[s.ce[a]]|=1ull<<s.ce[b];r.adj[s.ce[b]]|=1ull<<s.ce[a];}return r;}
static int verts(const S&s,int*v){int n=0;for(int d=0;d<6*s.F;d++)v[d]=-1;for(int d=0;d<6*s.F;d++)if(v[d]<0){int x=d;do{v[x]=n;int t=s.tw[x];x=t/6*6+(t%6+1)%6;}while(x!=d);n++;}return n;}
static S attach(const S&s,int h){S r=s;r.F=s.F+4;r.adj[r.nc]=0;for(int f=0;f<4;f++){r.ty[s.F+f]=!s.ty[h];r.ce[s.F+f]=s.nc;r.fa[s.F+f]=f;for(int i=0;i<6;i++)r.tw[6*(s.F+f)+i]=6*s.F+C[f][i];}r.nc++;return remove2(r,h,s.F,0);}


static u8 VF[4][6];static const int MM[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};
static string surf(const S&s){int d=DN;DN=0;string c=code(s);DN=d;return c;}
static string rooted(const S&s,int h,int o,int*q,int*of){int id[24],n=1;memset(id,-1,sizeof id);id[h]=0;of[0]=o;q[0]=h;string c;for(int x=0;x<n;x++){int g=q[x];c.push_back(s.ty[g]);for(int i=0;i<6;i++){int t=s.tw[6*g+(i+of[x])%6],g2=t/6,p=t%6;if(id[g2]<0){id[g2]=n;of[n]=p&~1;q[n++]=g2;}c.push_back(6*id[g2]+(p-of[id[g2]]+6)%6);}}return c;}
static S mirror(const S&s){S r=s;for(int g=0;g<s.F;g++){r.ty[g]=!s.ty[g];for(int i=0;i<6;i++){int t=s.tw[6*g+i];r.tw[6*g+(6-i)%6]=t/6*6+(6-t%6)%6;}}return r;}
template<class Fn>static void folds(const S&a,bool dn,Fn fn){int v[144];verts(a,v);for(int x=0;x<a.F;x++)for(int y=0;y<a.F;y++){if(a.ty[x]!=0||a.ty[y]!=1)continue;if(dn&&(a.adj[a.ce[x]]>>a.ce[y]&1))continue;bool ad=false;for(int i=0;i<6;i++)ad|=a.tw[6*x+i]/6==y;if(!ad)continue;
  bool emb=true;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)emb&=v[6*x+i]!=v[6*x+j]&&v[6*y+i]!=v[6*y+j];if(!emb)continue;int sv=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++)sv+=v[6*x+i]==v[6*y+j];
  for(int sh=0;sh<6;sh+=2){int e=0,s0=0;bool fx[6];for(int i=0;i<6;i++){fx[i]=a.tw[6*x+i]==6*y+(sh-i+6)%6;e+=fx[i];}for(int i=0;i<6;i++)s0+=fx[i]&&!fx[(i+5)%6];if(e==0||e==6||s0!=1||sv!=e+1)continue;fn(x,y,sh);}}}
struct P{int k,x,y,z;bool operator==(const P&o)const{return k==o.k&&x==o.x&&y==o.y&&z==o.z;}};
struct Fl{S s;P pos[16];int R[16][4];};
static P nbr(P c,int p){int d=c.k?-1:1;P r=c;r.k=!c.k;if(p==1)r.x+=d;if(p==2)r.y+=d;if(p==3)r.z+=d;return r;}
static void perm(int fa,int fb,int sh,int*G){G[fa]=fb;for(int i=0;i<6;i+=2){int t=VF[fa][i],m=VF[fb][((sh-i+1)%6+6)%6];for(int z=0;z<4;z++)if(z!=fb&&MM[fb][z]==m)G[t]=z;}}
static void pr(const S&s){printf(" %d",s.ng);for(int i=0;i<s.ng;i++)printf(" %d,%d,%d,%d,%d",s.gl[i][0],s.gl[i][1],s.gl[i][2],s.gl[i][3],s.gl[i][4]);}
int main(int ac,char**av){int KC=atoi(av[1]),KT=atoi(av[2]),FT=atoi(av[3]),J=atoi(av[4]),FC=atoi(av[5]);long cap=atol(av[6]);int CF=atoi(av[7]),c0=atoi(av[8]),F0=atoi(av[9]),part=atoi(av[10]),parts=atoi(av[11]);cell(C);DN=1;
  for(int r=0;r<4;r++)for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){if(a==b||a==c||b==c||a==r||b==r||c==r)continue;int p[4]={r,a,b,c},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v%2==0&&a<b&&a<c){int f[3]={a,b,c};for(int k=0;k<3;k++){VF[r][2*k]=f[k];VF[r][2*k+1]=MM[r][f[(k+2)%3]];}}}
  // catalogue of balls, outside up to 12 faces
  vector<S> B;unordered_map<string,vector<int>> cat;{vector<S> L;unordered_map<string,int> id;S s;for(int t=0;t<2;t++){memset(&s,0,sizeof s);s.F=4;s.nc=1;for(int f=0;f<4;f++){s.ty[f]=t;s.ce[f]=0;s.fa[f]=f;for(int i=0;i<6;i++)s.tw[6*f+i]=C[f][i];}string c=code(s)+char(1);id[c]=1;L.push_back(s);}
    for(size_t z=0;z<L.size();z++){S a=L[z];cat[surf(a)].push_back(z);auto add=[&](const S&b){string c=code(b)+char(b.nc);if(id.emplace(c,1).second)L.push_back(b);};folds(a,true,[&](int x,int y,int sh){add(remove2(a,x,y,sh));});if(a.nc<KC&&a.F+2<=CF)for(int h=0;h<a.F;h++)add(attach(a,h));}B.swap(L);}
  fprintf(stderr,"catalogue %zu balls %zu surfaces\n",B.size(),cat.size());
  // flat balls
  vector<Fl> T;unordered_map<string,int> ti;{Fl f;memset(&f,0,sizeof f);f.s=B[0];f.pos[0]={0,0,0,0};for(int i=0;i<4;i++)f.R[0][i]=i;T.push_back(f);ti[code(f.s)]=1;
    for(size_t z=0;z<T.size();z++){Fl a=T[z];if(a.s.nc>=KT)continue;for(int h=0;h<a.s.F;h++){Fl b=a;int c=a.s.ce[h];P np=nbr(a.pos[c],a.R[c][a.s.fa[h]]);bool occ=false;for(int i=0;i<a.s.nc;i++)occ|=a.pos[i]==np;if(occ)continue;
        b.s=attach(a.s,h);int nw=a.s.nc;b.pos[nw]=np;int G[4];u8*g=b.s.gl[b.s.ng-1];perm(g[1],g[3],g[4],G);for(int i=0;i<4;i++)b.R[nw][G[i]]=b.R[c][i];
        bool prog=true,bad=false;while(prog){prog=false;int fx=-1,fy,fs;folds(b.s,true,[&](int x,int y,int sh){if(fx>=0)return;int cx=b.s.ce[x],cy=b.s.ce[y];if(!(nbr(b.pos[cx],b.R[cx][b.s.fa[x]])==b.pos[cy]))return;int H[4];perm(b.s.fa[x],b.s.fa[y],sh,H);for(int i=0;i<4;i++)if(b.R[cy][H[i]]!=b.R[cx][i])return;fx=x;fy=y;fs=sh;});if(fx>=0){b.s=remove2(b.s,fx,fy,fs);prog=true;}}
        for(int x=0;x<b.s.F;x++){int cx=b.s.ce[x];P q=nbr(b.pos[cx],b.R[cx][b.s.fa[x]]);for(int i=0;i<b.s.nc;i++)bad|=b.pos[i]==q;}if(bad||b.s.F>FT)continue;if(ti.emplace(code(b.s),1).second)T.push_back(b);}}}
  {int c[20][30]={{0}};for(auto&f:T)c[f.s.nc][f.s.F]++;fprintf(stderr,"flat balls:");for(int k=1;k<20;k++)for(int F=0;F<30;F++)if(c[k][F])fprintf(stderr," %dcells/F%d:%d",k,F,c[k][F]);fprintf(stderr,"\n");}
  int tn=-1;for(auto&f:T){tn++;if(f.s.nc!=c0||f.s.F!=F0||tn%parts!=part)continue;S w=mirror(f.s);vector<P> out;w.ng=0;memset(w.adj,0,sizeof w.adj);
    for(int h=0;h<w.F;h++){int c=f.s.ce[h];P o=nbr(f.pos[c],f.R[c][f.s.fa[h]]);int i=0;for(;i<(int)out.size();i++)if(out[i]==o)break;if(i==(int)out.size())out.push_back(o);w.ce[h]=i;w.fa[h]=10+h;}
    int no=out.size();w.nc=no;for(int i=0;i<no;i++)for(int p=0;p<4;p++)for(int j=0;j<no;j++)if(nbr(out[i],p)==out[j])w.adj[i]|=1ull<<j;
    vector<vector<S>> Qb(40);Qb[w.F].push_back(w);long ns=0;unordered_map<string,int> sn;sn[code(w)]=1;unordered_map<string,int> seen;long hit=0;
    while(ns<cap){int bk=0;while(bk<40&&Qb[bk].empty())bk++;if(bk==40)break;S a=Qb[bk].back();Qb[bk].pop_back();ns++;
      if(a.F<=CF){S m=mirror(a);string c=surf(m);auto it=cat.find(c);if(it!=cat.end())for(int bi:it->second){const S&b=B[bi];int tot=a.nc-no+b.nc;int qb[24],ob[24],qm[24],om[24];bool got=false;
          for(int h=0;h<b.F&&!got;h++)for(int o=0;o<6&&!got;o+=2)if(rooted(b,h,o,qb,ob)==c)got=true;
          for(int h=0;h<m.F;h++)for(int o=0;o<6;o+=2){if(rooted(m,h,o,qm,om)!=c)continue;S r=a;bool ok=true;for(int i=0;i<b.nc;i++)r.adj[a.nc+i]=b.adj[i]<<a.nc;
            for(int i=0;i<b.ng;i++){memcpy(r.gl[r.ng],b.gl[i],5);r.gl[r.ng][0]+=a.nc;r.gl[r.ng++][2]+=a.nc;}
            for(int x=0;x<b.F&&ok;x++){int A=a.ce[qm[x]],D=a.nc+b.ce[qb[x]];if(r.adj[A]>>D&1){ok=false;break;}r.adj[A]|=1ull<<D;r.adj[D]|=1ull<<A;u8*g=r.gl[r.ng++];g[0]=A;g[1]=a.fa[qm[x]];g[2]=D;g[3]=b.fa[qb[x]];g[4]=((ob[x]-om[x])%6+6)%6;}
            if(!ok)continue;hit++;string key;char bf[32];sprintf(bf,"%d",tot);key=bf;if(seen[key]++>=(tot==f.s.nc?400:60))continue;
            printf("FILL flat %d cells %d F %d new %d no %d own",tn,f.s.nc,f.s.F,tot,no);for(int x=0;x<f.s.F;x++)printf(" %d:%d",f.s.ce[x],f.s.fa[x]);printf(" pos");for(int i=0;i<f.s.nc;i++)printf(" %d,%d,%d,%d,%d%d%d%d",f.pos[i].k,f.pos[i].x,f.pos[i].y,f.pos[i].z,f.R[i][0],f.R[i][1],f.R[i][2],f.R[i][3]);printf(" glue");pr(r);puts("");}}}
      auto add=[&](const S&b){string c=code(b)+char(b.nc);if(sn.emplace(c,1).second)Qb[b.F+(b.nc-no)/2].push_back(b);};
      folds(a,true,[&](int x,int y,int sh){add(remove2(a,x,y,sh));});if(a.nc-no<J&&a.F+2<=FC)for(int h=0;h<a.F;h++)add(attach(a,h));}
    fprintf(stderr,"flat ball %d: %d cells F%d, states %zu%s, fillings %ld:",tn,f.s.nc,f.s.F,(size_t)ns,ns>=cap?" (capped)":"",hit);for(auto&x:seen)fprintf(stderr," %s cells x%d",x.first.c_str(),x.second);fprintf(stderr,"\n");fflush(stdout);}
}
