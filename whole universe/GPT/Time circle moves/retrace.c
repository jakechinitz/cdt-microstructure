#include "move.h"
int main(int argc,char**argv){
 init();TG=512;K0=log(4);K4=.8;EPS=.0005;
 char fn[256];sprintf(fn,"old512_%s_4000_r12_4000.txt",argv[1]);reload(fn);
 int x[60],side[60],y[60],k=0; double r[60];
 sprintf(fn,"bridge%s.in",argv[1]);FILE *f=fopen(fn,"r");
 while(fscanf(f,"%d%d%d",&x[k],&side[k],&y[k])==3)k++;
 fclose(f);
 for(int j=0;j<2*k;j++){
  int h=j<k?j:2*k-1-j;reset_();
  if(j<k){
   if(!split_(x[h],y[h],side[h],1))return 3;
   r[h]=lastA;
  }else{
   if(!merge_(x[h],1)||lastY!=y[h]||fabs(lastA*r[h]-1)>1e-10)return 4;
  }
  sprintf(fn,"path%s_%d.txt",argv[1],j+1);
  dump(fn);printf("%d,%d,%d,%.15g\n",j+1,N4,N0,lastA);
 }
 return 0;
}
