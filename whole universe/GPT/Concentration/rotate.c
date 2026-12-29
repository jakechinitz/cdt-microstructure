#include "../Local mixing/mix.c"
#define MAXSIDE 1200
static long calls,found,eligible,legal,shorter,longer,yes,delta,inc,dec;
static int last_delta,affected;
static int where5(int*F,int x){for(int i=0;i<5;i++)if(F[i]==x)return i;return -1;}
static int root_(int*P,int i){while(i!=P[i])i=P[i]=P[P[i]];return i;}
static void link_(int*P,int x,int y){int u=root_(P,x),v=root_(P,y);P[u]=v;}
typedef struct{int old[5],to[5],label[10],w[5],z[5],id;} Row;
static Row S[MAXSIDE];
static void replace(int n,int back){
 for(int i=0;i<n;i++)delc(S[i].id);
 for(int i=0;i<n;i++){
  Row*r=S+i;int *p=back?r->old:r->to,*w=back?r->w:r->z,k=0;np=0;
  for(int j=0;j<5;j++)for(int a=j+1;a<5;a++){
    setp(p[j],p[a],r->label[k++]);pw[np-1]=w[a]-w[j];
  }
  r->id=fre[nfre-1];addc(p);np=0;
 }
}
// Cut is a complete spatial boundary, with positive and negative collars.
// Restrict to collars with disjoint sets of exterior vertices.
static int twist(int*F,int shift){
 static int parent[MV],stamp[MV],tick,cs[MAXSIDE],num;
 int temp[4],o[3],pos[5],neg[5],h[5]={0};
 for(int i=0;i<5;i++)for(int j=0;j<i;j++)if(F[j]==F[i]||raw(F[i],F[j]))return 0;
 for(int i=0;i<5;i++){
  int n=0;for(int j=0;j<5;j++)if(i!=j)temp[n++]=F[j];
  if(!fnd(key(temp,4))||star(temp,4,o,2)!=2)return 0;
  pos[i]=neg[i]=-1;
  for(int j=0;j<2;j++){
   int x=-1,t=0;
   for(int a=0;a<5;a++)if(where5(F,C[o[j]][a])<0)x=C[o[j]][a];
   if(x<0)return 0;
   for(int a=0;a<4&&!t;a++)t=raw(temp[a],x);
   if(t>0)pos[i]=x;else if(t<0)neg[i]=x;
  }
  if(pos[i]<0||neg[i]<0)return 0;
  if(i)h[i]=WW(F[0],F[i]);
 }
 found++;num=0;
 if(++tick==2000000000){memset(stamp,0,sizeof stamp);tick=1;}
 for(int a=0;a<5;a++)for(int b=0;b<sn[F[a]];b++){
  int c=st[F[a]][b],prior=0,ext=-1;
  for(int z=0;z<a;z++)if(has(c,F[z]))prior=1;
  if(prior)continue;
  if(num>=MAXSIDE)return 0;cs[num++]=c;
  for(int i=0;i<5;i++){
   int u=C[c][i];if(where5(F,u)>=0)continue;
   if(stamp[u]!=tick){stamp[u]=tick;parent[u]=u;}
   if(ext>=0)link_(parent,ext,u);else ext=u;
  }
  assert(ext>=0);
 }
 int plus=root_(parent,pos[0]),minus=root_(parent,neg[0]);
 if(plus==minus)return 0;
 for(int i=1;i<5;i++)if(root_(parent,pos[i])!=plus||root_(parent,neg[i])!=minus)return 0;
 int before[3]={sn[F[0]],sn[F[1]],sn[F[2]]},n=0;
 for(int b=0;b<num;b++){
  int c=cs[b],*p=C[c],which=-1;
  for(int i=0;i<5;i++)if(where5(F,p[i])<0){which=root_(parent,p[i]);break;}
  if(which==minus)continue;
  if(which!=plus)return 0;
  Row*r=S+n++;r->id=c;int k=0;
  for(int i=0;i<5;i++){
   int a=where5(F,p[i]),x=a>=0&&a<3?(a+shift)%3:a;
   r->old[i]=p[i];r->to[i]=x<0?p[i]:F[x];
   r->w[i]=i?WW(p[0],p[i]):0;
   r->z[i]=r->w[i]+(a<0?0:h[x]-h[a]);
   for(int j=i+1;j<5;j++)r->label[k++]=raw(p[i],p[j]);
  }
 }
 eligible++;int old4=N4,old0=N0;replace(n,0);
 assert(old4==N4&&old0==N0);
 // Stars off the boundary are isomorphic. Recheck every boundary subface.
 int ok=1;
 for(int size=3;size>=1&&ok;size--)for(int m=1;m<31&&ok;m++){
  if(__builtin_popcount(m)!=size)continue;
  int a=0;for(int i=0;i<5;i++)if(m>>i&1)temp[a++]=F[i];
  ok=cone(temp,size);
 }
 if(ok){
  legal++;
  for(int i=0;i<3&&ok;i++)if(walk_bound(F[i],FIX-1,0)){ok=0;shorter++;}
  if(ok&&!has_loop()){ok=0;longer++;}
 }
 if(!ok){replace(n,1);assert(wit_ok());return 0;}
 last_delta=0;int peak0=0,peak1=0;
 for(int i=0;i<3;i++){
  int u=sn[F[i]];last_delta+=abs(before[i]-u);
  if(peak0<before[i])peak0=before[i];if(peak1<u)peak1=u;
 }
 last_delta/=2;delta+=last_delta;affected+=last_delta>0;inc+=peak1>peak0;dec+=peak1<peak0;yes++;
 return 1;
}
static int rotate_step(void){
 calls++;np=0;int p[5];memcpy(p,C[alive[RI(N4)]],20);
 for(int i=4;i>0;i--){int j=RI(i+1),t=p[i];p[i]=p[j];p[j]=t;}
 for(int i=0;i<4;i++)for(int j=0;j<i;j++)if(raw(p[i],p[j]))return 0;
 int o[240],n=star(p,3,o,240);if(n>240)return 0;
 int c=o[RI(n)],r=RI(2);
 for(int a=0;a<5;a++){int v=C[c][a];if(v!=p[0]&&v!=p[1]&&v!=p[2]&&r--==0){p[4]=v;break;}}
 return twist(p,1+RI(2));
}
