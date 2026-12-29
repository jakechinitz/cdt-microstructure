#include "hop.h"
int main(int argc,char**argv){
 init();K0=log(4);K4=.8;EPS=.0005;TG=512;
 reload("../Time circle moves/old512_3_4000_r12_4000.txt");
 for(int i=0;i<2;i++){
  Hop h={.a={.x=13,.y=21167,.sign=-1,.spatial=1},.w=i?25465:9};
  if(!hop(&h,1,0))return 3;
  printf("w %d dx %d dw %d B %d ratio %.15g\n",h.w,h.dx,h.dw,h.a.b,lastA);
  double a=lastA;dump(i?"hop2.txt":"hop1.txt");
  h.a.spatial=0;
  if(!hop(&h,1,0))return 4;
  if(fabs(a*lastA-1)>1e-10)return 5;
  dump(i?"hop2back.txt":"hop1back.txt");
 }
}
