// Resumable long run. GPT's sampler and both of its volume moves, interleaved.
// args: name startstem seed seconds maxsweeps target mixed(1/0)
#include <time.h>
// Initialization only, never used inside the production Markov chain.
static void new_seed(int p){
 assert(BINS==20 && (p==7 || p==0));
 seed(BINS,p);
 double a=phaseR(binsT);
 if(p){assert(N4==3920 && a<1e-10);return;}
 // Bring the 400-piece minimal product up to 1024 with legal spatial
 // subdivisions on four consecutive levels. No assumed profile in sampling.
 assert(N4==400);
 total=countpart(NULL,N4,1);correcting=1;
 for(int j=0;j<104;j++){
   int level=8+j%4, ok=0;
   for(int tries=0;tries<50000 && !ok;tries++){
     int c=alive[RI(N4)];
     if(interval[c]!=level)continue;
     Patch x;
     if(!spatialBase(c,RI(5),vfre[nv-1],&x))continue;
     if(x.bins[0]!=level && x.bins[1]!=level)continue;
     if(x.bins[0]!=level-1 && x.bins[1]!=level-1)continue;
     if(replaceS(x,1)){
       nv--;binsT[level]+=3;binsT[level-1]+=3;ok=1;
     }
   }
   assert(ok);
 }
 checkLabels();
 assert(N4==1024 && N0+nv==MV);
 a=phaseR(binsT); assert(a>.50 && a<.65);
}

static Web webS;
typedef struct{long long sweep;u64 rng[8],draw;long long hits[8];double secs;}Head;
static Head hd;
static double wall(void){return (double)clock()/CLOCKS_PER_SEC;}
static void putState(char*name){
 char a[300];sprintf(a,"%s.state",name);
 captureR(&webS);memcpy(hd.rng,s_,sizeof s_);hd.draw=draw;
 FILE*f=fopen(a,"wb");assert(f);assert(fwrite(&hd,sizeof hd,1,f)==1&&fwrite(&webS,sizeof webS,1,f)==1);assert(!fclose(f));
}
int main(int argc,char**argv){
 _Static_assert(sizeof(Head)==152 && sizeof(Web)==720192,"checkpoint");assert(argc==9);assert(!getenv("KK")&&!getenv("LL")&&!getenv("DD"));char*name=argv[1],fn[300];int seedR=atoi(argv[3]);double lim=atof(argv[4]),t0=wall();long long maxs=atoll(argv[5]);int mixed=atoi(argv[7]);
 _Static_assert(sizeof s_<=sizeof hd.rng,"rng");
 strictPeriod=FIX=0;paired=1;TG=atoi(argv[6]);EPS=.02;
 s_[0]^=seedR*0x9e3779b97f4a7c15ULL;draw=seedR;readangle(1);assert(alpha==1.);K0=log(4.);K4=.8;if(getenv("KK")){DEL=atof(getenv("DD"));K0=atof(getenv("KK"))+6*DEL;}if(getenv("LL"))LAYER=1;
 for(int j=0;j<99;j++)R();init();events=NULL;batches=NULL;
 FILE*f=fopen(argv[8],"rb");assert(f||!strcmp(argv[8],"-"));
 if(f){
   assert(fread(&hd,sizeof hd,1,f)==1&&fread(&webS,sizeof webS,1,f)==1);fclose(f);
   loadR(&webS);total=countpart(NULL,N4,1);assert(!memcmp(&total,&webS.geom,sizeof total));memcpy(s_,hd.rng,sizeof s_);draw=hd.draw;
 }else{
   if(argv[2][0]=='=')new_seed(atoi(argv[2]+1));else{loadweb(argv[2]);nv=0;for(int j=MV-1;j>=0;j--)if(!sn[j])vfre[nv++]=j;}total=countpart(NULL,N4,1);
 }
 correcting=1;
 char part[300];sprintf(part,"%s_%07lld",name,hd.sweep);
 sprintf(fn,"%s.csv",part);assert(freopen(fn,"w",stdout));
 sprintf(fn,"%s.len",part);lengthFile=fopen(fn,"w");sprintf(fn,"%s.geom",part);diag=fopen(fn,"w");
 sprintf(fn,"%s.vol",part);FILE*vol=fopen(fn,"w");sprintf(fn,"%s.bin",part);FILE*bin=fopen(fn,"wb");assert(lengthFile&&diag&&vol&&bin);
 double s0=hd.secs;
 while(hd.sweep<maxs&&wall()-t0<lim){
   for(int k=1;k<=10;k+=2){sweepR((int)hd.sweep+k);if(!LAYER)batch((int)hd.sweep+k);sweepR((int)hd.sweep+k+1);}
   hd.sweep+=10;double A=phaseR(binsT);
   if(mixed){memset(hits,0,sizeof hits);
     int nt=(int)(5000LL*TG/1024),ns=(int)(14000LL*TG/1024);
     for(int q=0;q<nt;q++)transferT(0);hd.hits[0]+=hits[6];long t6=hits[6];
     for(int q=0;q<ns;q++)transferS(0);hd.hits[1]+=hits[6]-t6;
     A=phaseR(binsT);}
   int pk=0;for(int i=0;i<MV;i++)if(sn[i]>pk)pk=sn[i];
   fprintf(vol,"%lld,%d,%d,%.5f,%d",hd.sweep,N4,N0,A,pk);for(int j=0;j<BINS;j++)fprintf(vol,",%d",binsT[j]);fputc('\n',vol);
   if(hd.sweep%100==0){checkLabels();measure2((int)hd.sweep,0);report_measure((int)hd.sweep);fflush(vol);fflush(diag);}
   if(hd.sweep%200==0)binaryR(bin,(int)hd.sweep);
 }
 hd.secs=s0+wall()-t0;fclose(vol);fclose(bin);fclose(lengthFile);fclose(diag);
 putState(name);
 fprintf(stderr,"%s sweep %lld seconds %.0f moves %lld %lld pieces %d points %d\n",name,hd.sweep,hd.secs,hd.hits[0],hd.hits[1],N4,N0);return 0;
}
