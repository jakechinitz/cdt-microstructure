#include "move.h"
static int original[12000][5],sg[12000][10],n,n0;
static void check(void){
 if(N4!=n||N0!=n0||nv!=MV-N0)exit(8);
 for(int i=0;i<n;i++){
  int *p=original[i],o[2],l=0;
  if(star(p,5,o,1)!=1)exit(9);
  for(int j=0;j<5;j++)for(int k=j+1;k<5;k++)if(raw(p[j],p[k])!=sg[i][l++])exit(10);
 }
}
int main(int argc,char**argv){
 init();K0=log(4);K4=.8;EPS=.0005;reload(argv[1]);TG=atoi(argv[2]);n=N4;n0=N0;
 if(n>12000)return 2;
 for(int i=0;i<n;i++){
  int *p=C[alive[i]],l=0;memcpy(original[i],p,20);
  for(int j=0;j<5;j++)for(int k=j+1;k<5;k++)sg[i][l++]=raw(p[j],p[k]);
 }
 int a=0,b=0,keep=0;double err=0,flow=0;
 for(int x=0;x<MV;x++)if(sn[x]){
  for(int i=-1;i<=1;i+=2){
   reset_();int y=vfre[nv-1];
   if(!split_(x,y,i,1))continue;
   double up=lastA;int m=lastNeutral;
   reset_();if(!merge_(x,1)||lastY!=y){printf("split failed reverse %d\n",x);return 3;}
   err=fmax(err,fabs(lastA*up-1));check();a++;
   flow+=sn[x]/(10.*n)*.5*fmin(up,1.);
   keep+=m;
  }
  reset_();if(!merge_(x,1))continue;
  int y=lastY,d=lastNeutral==2?1:-1;double down=lastA;
  reset_();if(!split_(x,y,d,1)){printf("merge failed reverse %d\n",x);return 4;}
  err=fmax(err,fabs(lastA*down-1));check();b++;
 }
 check();
 printf("%s,%d,%d,%d,%d,%d,%.5g,%.10g\n",argv[1],n,n0,a,keep,b,err,flow);
 return err>1e-10;
}
