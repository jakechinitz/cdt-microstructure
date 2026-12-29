#define TESTMAIN
#include "u.c"
int main(int a,char**v){ // mode ns gap maxv maxn K0 K4
 int mode=atoi(v[1]);long ns=atol(v[2]);int gap=atoi(v[3]);MAXV=atoi(v[4]);MAXN=atoi(v[5]);K0=atof(v[6]);K4=atof(v[7]);EPS=0;TG=0;s_[0]^=atol(v[8])*0x9e3779b97f4a7c15ULL;for(int i=0;i<99;i++)R();init();
 if(!mode){plain=1;for(int o=0;o<6;o++){int w[5],e=0;for(int i=0;i<6;i++)if(i!=o)w[e++]=i;np=0;addc(w);}nv=0;for(int i=60;i>=6;i--)vfre[nv++]=i;}else{seed(3);}
 for(long k=0;k<ns;k++){for(int i=0;i<gap;i++)step();for(int i=0;i<N4;i++){int*w=C[alive[i]];printf("%d %d %d %d %d ",w[0],w[1],w[2],w[3],w[4]);}if(mode){printf("|");for(u64 i=0;i<=(1<<HB)-1;i++)if(T[i].k&&T[i].k<(1ull<<30)&&T[i].l){int x=(int)(T[i].k>>15)-1,y=(int)(T[i].k&32767)-1;printf(" %d %d",T[i].l>0?x:y,T[i].l>0?y:x);}}printf("\n");}
 for(int i=2;i<15;i++)if(tr[i])fprintf(stderr,"%d:%ld/%ld ",i,ac[i],tr[i]);fprintf(stderr,"\n");return 0;}
