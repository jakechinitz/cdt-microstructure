// Replay selected edge subdivisions of the saved universe with actual C validation.
// Force the Metropolis coin to succeed so this tests support, not acceptance rate.
#define TESTMAIN
#ifdef BEFORE
#include "u_received.c"
#else
#include "u_checked.c"
#endif
static void loadfile(FILE *fp){
 int a[5],z;
 while(fscanf(fp,"%d",&a[0])==1){
  for(int j=1;j<5;j++)if(fscanf(fp,"%d",&a[j])!=1)exit(2);
  np=0;
  for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
   if(fscanf(fp,"%d",&z)!=1)exit(2);
   if(adj(a[i],a[j])&&raw(a[i],a[j])!=z)exit(3);
   setp(a[i],a[j],z);
  }
  addc(a);
 }
 np=0;
}
static int baseline[2000][5],labels[2000][10];
int main(int argc,char **argv){
 if(argc!=2)return 1;
 init();FILE *fp=fopen(argv[1],"r");if(!fp)return 2;
 loadfile(fp);fclose(fp);int n=N4,m=MV-1;
 if(sn[m]||n!=1066)return 4;
 for(int i=0;i<n;i++){
  int *p=C[alive[i]],l=0;memcpy(baseline[i],p,20);
  for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)labels[i][l++]=raw(p[a],p[b]);
 }
 int x,y,how;
 printf("x,y,proposal,degree,forward,reverse,restored\n");
 while(scanf("%d%d%d",&x,&y,&how)==3){
  int edge[2]={x,y},s[41],v[64],nv_=2,t=raw(x,y);
  v[0]=x;v[1]=y;
  no=star(edge,2,s,40);nn_=0;np=0;
  if(no!=20&&no!=22)return 5;
  for(int i=0;i<no;i++){
   int *p=C[s[i]];memcpy(old_[i],p,20);
   for(int j=0;j<5;j++){
    int k=0;while(k<nv_&&v[k]!=p[j])k++;
    if(k==nv_)v[nv_++]=p[j];
   }
   for(int k=0;k<2;k++){for(int j=0;j<5;j++)nw[nn_][j]=p[j]==edge[k]?m:p[j];nn_++;}
  }
  for(int j=0;j<nv_;j++)setp(m,v[j],how==2?(j==0?-t:j==1?t:0):(j==how?0:raw(edge[how],v[j])));
  int deg=no,up=doit(1.),dn=0,restored=0;
  if(up){
   int tmp[40][5];memcpy(tmp,old_,20*no);memcpy(old_,nw,20*nn_);memcpy(nw,tmp,20*no);
   int tmpn=no;no=nn_;nn_=tmpn;np=0;setp(x,y,t);
   dn=doit(1.);
   if(!dn){
    // Reset from immutable baseline, so every test starts at the same web.
    while(N4)delc(alive[N4-1]);
    for(int i=0;i<n;i++){
     int l=0,*p=baseline[i];np=0;
     for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)setp(p[a],p[b],labels[i][l++]);
     addc(p);
    }
   }
  }
  np=0;if(N4!=n)return 6;
  for(int i=0;i<n;i++){
   int ids[2],l=0,*p=baseline[i];if(star(p,5,ids,2)!=1)return 7;
   for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)if(raw(p[a],p[b])!=labels[i][l++])return 8;
  }
  restored=up&&dn;
  printf("%d,%d,%d,%d,%d,%d,%d\n",x,y,how,deg,up,dn,restored);
 }
 return 0;
}
