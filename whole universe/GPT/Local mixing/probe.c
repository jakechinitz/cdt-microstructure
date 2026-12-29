#include "mix.c"
static void loadweb(char*stem){
 char path[400];sprintf(path,"%s.txt",stem);FILE*f=fopen(path,"r");assert(f);
 sprintf(path,"%s.wind",stem);FILE*w=fopen(path,"r");assert(w);
 int p[5],z[5]={0};
 while(fscanf(f,"%d%d%d%d%d",p,p+1,p+2,p+3,p+4)==5){
  np=0;for(int i=1;i<5;i++)assert(fscanf(w,"%d",z+i)==1);
  for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
   int l;assert(fscanf(f,"%d",&l)==1);setp(p[i],p[j],l);pw[np-1]=z[j]-z[i];
  }
  addc(p);
 }
 np=0;fclose(w);fclose(f);assert(has_loop());
}
static void digest(u64*hash){
 np=0;u64 z=0,s=0;for(int i=0;i<N4;i++){
  int p[5];memcpy(p,C[alive[i]],20);srt(p,5);
  u64 h=1;for(int j=0;j<5;j++){
   h=h*1000003+p[j];for(int l=0;l<j;l++)h=h*53+raw(p[l],p[j])+7*WW(p[l],p[j])+23;
  }
  z+=h;s+=h*h;
 }
 hash[0]=z;hash[1]=s;
}
int main(int argc,char**argv){
 assert(argc==4);init();FIX=10;K0=log(4.);K4=.8;EPS=.0005;TG=atoi(argv[2]);
 if(!strcmp(argv[1],"seed")){FIX=3;seed(3,0);assert(has_loop());}else loadweb(argv[1]);
 u64 before[2],after[2];digest(before);
 int ntot=N4,ncase[3]={0},chg[3]={0},multi=0,sz[3]={0},single=0;
 static int pp[MC][5];for(int i=0;i<N4;i++)memcpy(pp[i],C[alive[i]],20);
 for(int i=0;i<ntot;i++)for(int j=0;j<5;j++)for(int l=j+1;l<5;l++){
  int q[5]={pp[i][j],pp[i][l]},n=2;
  for(int t=0;t<5;t++)if(t!=j&&t!=l)q[n++]=pp[i][t];
  for(int z=0;z<4;z++){
   int k=z==0?2:3,kind=3-k,*face=k==2?q:q+2;
   H *h=fnd(key(face,k));if(!h||h->c!=(k==2?6:4))continue;
   int o[6];int ns=star(face,k,o,6),mini=1;
   for(int c=0;c<ns;c++){
    int b[5];memcpy(b,C[o[c]],20);srt(b,5);int t[5];memcpy(t,q,20);srt(t,5);
    if(memcmp(b,t,20)<0)mini=0;
   }
   if(!mini)continue;
   for(int ind=0;ind<(k==2?1:2);ind++){
    np=0;if(!trade(face,k,q[ind],1,z-2))continue;
    int dx=D,lab=LA,ab[3],xy[2];double a=ratio;
    memcpy(ab,FP,12);memcpy(xy,RP,8);
    if(dx&&!chg[kind]){char stem[100];sprintf(stem,"%s_move%d",argv[3],kind);save2(stem,1);}
    ncase[kind]++;chg[kind]+=dx!=0;sz[kind]+=abs(dx);
    assert(trade(k==2?ab:xy,5-k,xy[0],1,lab));
    assert(D==-dx&&fabs(a*ratio-1)<1e-11&&wit_ok());
    digest(after);assert(!memcmp(before,after,16));
   }
  }
  if(fnd(key(q,2))->c<1)abort();
  for(int b=0;b<2;b++)for(int sign=-1;sign<=1;sign+=2){
   np=0;if(!block(q[b],q[1-b],sign))continue;
   int dx=D,w=LA;
   if(dx&&!chg[2]){char stem[100];sprintf(stem,"%s_move2",argv[3]);save2(stem,1);}
   ncase[2]++;chg[2]+=dx!=0;sz[2]+=abs(dx);multi+=w>1;single+=w==1;
   assert(block(q[b],q[1-b],sign));assert(D==-dx&&wit_ok()&&LA==w);
   digest(after);assert(!memcmp(before,after,16));
  }
 }
 printf("%s",argv[3]);for(int i=0;i<3;i++)printf(",%d,%d,%d",ncase[i],chg[i],sz[i]);
 printf(",%d,%d\n",single,multi);
}
