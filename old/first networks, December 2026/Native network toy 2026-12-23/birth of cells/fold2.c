// Full check of every pocket birth in flat space (old: 128 cells, new: 138). Faces, then edges, then points, by separate rules.
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define ML 69
static int P[12][4],PI[12][4],k12,cdx[4][4][4],ed[24][3];
static const int M[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};
static int find(int a,int b,int c,int d){for(int k=0;k<12;k++)if(P[k][0]==a&&P[k][1]==b&&P[k][2]==c&&P[k][3]==d)return k;return -1;}
typedef struct{int n,nb[ML][4],g[ML][4],va[ML][4],pa[ML][4];}Web;static Web O,N;
static int load(const char*f,Web*w){FILE*h=fopen(f,"r");fscanf(h,"%d",&w->n);int a,p,b,x,y,z,t;while(fscanf(h,"%d %d %d %d %d %d %d",&a,&p,&b,&x,&y,&z,&t)==7){int g=find(x,y,z,t);w->nb[a][p]=b;w->g[a][p]=g;w->va[b][P[g][p]]=a;w->pa[b][P[g][p]]=p;}fclose(h);return 0;}
// edge (a,b,l) with a<b : midpoint ab to corner l. index 0..11
static int ei[4][4][4];static int EA[12][3];
#define NC 280
static int id(int top,int kind,int c){return top?140+kind*70+c:kind*70+c;} // top=1: ends of old cells. 0: beginnings of new cells
static int uf[NC*12*3+10];static int fd(int*f,int a){while(f[a]!=a){f[a]=f[f[a]];a=f[a];}return a;}
int main(int ac,char**av){for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;int p[4]={a,b,c,d},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v&1)continue;for(int i=0;i<4;i++){P[k12][i]=p[i];PI[k12][p[i]]=i;}k12++;}
 int z=0;for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)for(int l=0;l<4;l++)if(l!=a&&l!=b){EA[z][0]=a;EA[z][1]=b;EA[z][2]=l;ei[a][b][l]=ei[b][a][l]=z++;}
 load("flat.txt",&O);load("one.txt",&N);int nO=O.n,nN=N.n;if(nO!=64||nN!=69){puts("sizes");return 1;}
 // fixed joins, all but the twin joins
 int T=NC*12;static int tri[NC*12],fn[NC*12*2],vl[NC*12],pt[NC*10];/* tri: component of the link. fn: face corner (side). vl: loop through time. */
 for(int i=0;i<T;i++)tri[i]=i,vl[i]=i;for(int i=0;i<2*T;i++)fn[i]=i;for(int i=0;i<NC*10;i++)pt[i]=i;
 #define UN(f,a,b) f[fd(f,a)]=fd(f,b)
 for(int top=0;top<2;top++){Web*w=top?&O:&N;for(int a=0;a<w->n;a++)for(int r=0;r<4;r++){int b=w->nb[a][r];int*G=P[w->g[a][r]];int ca=id(top,0,a),cb=id(top,1,b);
   for(int o=0;o<4;o++)for(int l=0;l<4;l++){if(o==r||l==r||l==o)continue;int e=ei[r][o][l],e2=ei[G[r]][G[l]][G[o]]; // M_ro - T_l goes to T_Go - M_{Gr,Gl}
     UN(tri,ca*12+e,cb*12+e2);UN(vl,ca*12+e,cb*12+e2);int s=EA[e][0]==r?0:1,s2=EA[e2][0]==G[r]?0:1;UN(fn,2*(ca*12+e)+s,2*(cb*12+e2)+s2);}
   for(int i=0;i<4;i++)if(i!=r){UN(pt,ca*10+i,cb*10+M[G[r]][G[i]]);UN(pt,ca*10+M[r][i],cb*10+G[i]);}}}
 for(int k=0;k<2;k++)for(int c=0;c<64;c++){int x=id(1,k,c),y=id(0,k,c);for(int e=0;e<12;e++){UN(tri,x*12+e,y*12+e);for(int s=0;s<2;s++)UN(fn,2*(x*12+e)+s,2*(y*12+e)+s);}for(int i=0;i<10;i++)UN(pt,x*10+i,y*10+i);}
 for(int i=0;i<T;i++)tri[i]=fd(tri,i),vl[i]=fd(vl,i);for(int i=0;i<2*T;i++)fn[i]=fd(fn,i);
 // reduce: components touching newborn cells only
 static int cs[NC*12],cm[NC*12],nc=0;for(int i=0;i<T;i++)cm[i]=-1;for(int k=0;k<2;k++)for(int c=64;c<69;c++)for(int e=0;e<12;e++){int t=tri[id(0,k,c)*12+e];if(cm[t]<0)cm[t]=nc,cs[nc++]=t;}
 static int F[400],VL[400],FN[400];static int fm[NC*24],nf=0,fc[2000];for(int i=0;i<2*T;i++)fm[i]=-1;static char sv[NC*12];
 for(int i=0;i<T;i++){int c=cm[tri[i]];int cell=i/12;int top=cell>=140,kc=(cell%140)%70;if(c<0)continue;if(kc>=(top?64:69))continue;F[c]++;if(!sv[vl[i]]){sv[vl[i]]=1;VL[c]++;}for(int s=0;s<2;s++){int f=fn[2*i+s];if(fm[f]<0){fm[f]=nf;fc[nf++]=c;FN[c]++;}}}
 fprintf(stderr,"edge classes touching newborns %d, face corners %d\n",nc,nf);
 int perm[120][5],np=0;for(int i0=0;i0<3125;i0++){int t=i0,q[5],u=0;for(int i=0;i<5;i++){q[i]=t%5;t/=5;u|=1<<q[i];}if(u==31)memcpy(perm[np++],q,sizeof q);}
 long tot=0,fp=0,epn=0,pp=0;long part[6]={0};
 for(int m=0;m<np;m++)for(int code=0;code<248832;code++){int h[5],t=code;for(int i=0;i<5;i++){h[i]=t%12;t/=12;}tot++;int*S=perm[m];
   // edge components and corners after the twin joins
   static int u1[400],u2[2000];for(int i=0;i<nc;i++)u1[i]=i;for(int i=0;i<nf;i++)u2[i]=i;int J[12];
   for(int A=0;A<5;A++){int*H=P[h[A]];int x=id(0,0,64+A),y=id(0,1,64+S[A]);for(int e=0;e<12;e++){int a=EA[e][0],b=EA[e][1],l=EA[e][2];int e2=ei[H[a]][H[b]][H[l]];UN(u1,cm[tri[x*12+e]],cm[tri[y*12+e2]]);
       for(int s=0;s<2;s++){int r=EA[e][s],s2=EA[e2][0]==H[r]?0:1;UN(u2,fm[fn[2*(x*12+e)+s]],fm[fn[2*(y*12+e2)+s2]]);}}}
   static int chi[400];memset(chi,0,4*nc);for(int i=0;i<nc;i++)chi[fd(u1,i)]+=2*VL[i]-F[i];for(int i=0;i<nf;i++)if(u2[i]==i)chi[fd(u1,fc[i])]+=2;int ok=1,bad=0;for(int i=0;i<nc;i++)if(u1[i]==i&&chi[i]!=4){ok=0;break;}
   if(!ok)continue;epn++;
   // points: two-colour the pieces round every point, colour flips only at twin joins. union-find with parity
   static int q[NC*10],pr[NC*10];static int init[NC*10];static int ready=0;if(!ready){for(int i=0;i<NC*10;i++)init[i]=fd(pt,i);ready=1;}
   int bd=0;static int U[NC*10],W[NC*10];memcpy(U,init,sizeof U);memset(W,0,sizeof W);
   for(int A=0;A<5&&!bd;A++){int*H=P[h[A]];int x=id(0,0,64+A),y=id(0,1,64+S[A]);for(int i=0;i<10;i++){int j;if(i<4)j=H[i];else{int a=0,b=0;for(int c=0;c<4;c++)for(int d=c+1;d<4;d++)if(M[c][d]==i){a=c;b=d;}j=M[H[a]][H[b]];}
      int p1=0,a=init[x*10+i];while(U[a]!=a){p1^=W[a];a=U[a];}int p2=0,b=init[y*10+j];while(U[b]!=b){p2^=W[b];b=U[b];}if(a==b){if((p1^p2)!=1){bd=1;break;}}else{U[a]=b;W[a]=p1^p2^1;}}}
   (void)q;(void)pr;(void)J;if(!bd){pp++;if(pp<20){printf("PASS");for(int i=0;i<5;i++)printf(" %d:%d",S[i],h[i]);puts("");}}
 }
 printf("tried %ld | every edge closes up as a sphere %ld | points also consistent %ld\n",tot,epn,pp);}
