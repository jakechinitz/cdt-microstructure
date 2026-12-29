typedef struct {u64 sw,seed,rg[4],measure;Web w;} StateR;
static StateR stR;
int main(int argc,char**argv){
 assert(argc==7); char*name=argv[1];u64 seed=atoi(argv[3]);int first=atoi(argv[4]),last=atoi(argv[5]);
 assert(first>=0&&last>first&&last<=100000&&first%100==0&&last%100==0);
 strictPeriod=FIX=0;paired=1;TG=1024;EPS=.02;s_[0]^=seed*0x9e3779b97f4a7c15ULL;draw=seed;
 readangle(1);assert(alpha==1.);K0=log(4.);K4=.8;
 for(int j=0;j<99;j++)R();init();events=NULL;batches=NULL;
 if(first){
    FILE*f=fopen(argv[6],"rb");assert(f&&fread(&stR,sizeof(stR),1,f)==1&&fgetc(f)==EOF);fclose(f);
    assert(stR.sw==first&&stR.seed==seed);loadR(&stR.w);memcpy(s_,stR.rg,sizeof s_);draw=stR.measure;
    counts z=countpart(NULL,N4,1);assert(!memcmp(&z,&total,sizeof z));
 }else{
    loadweb(argv[2]);nv=0;for(int j=MV-1;j>=0;j--)if(!sn[j])vfre[nv++]=j;
    total=countpart(NULL,N4,1);captureR(&tmp);loadR(&tmp);
 }
 correcting=1;diag=openR(name,"geom",0);lengthFile=openR(name,"len",0);
 FILE*vol=openR(name,"vol",0),*frames=openR(name,"bin",1);char fn[250];sprintf(fn,"%s.csv",name);assert(freopen(fn,"wx",stdout));
 for(int k=first+1;k<=last;k+=2){
    sweepR(k);batch(k);sweepR(k+1);
    if((k+1)%10)continue;
    phaseR(binsT);
    for(int q=0;q<5000;q++)transferT(0);
    for(int q=0;q<14000;q++)transferS(0);
    for(int q=0;q<100;q++)relocate(0);
    int sw=k+1;
    if(sw%100==0)checkLabels();
    double a=phaseR(binsT);int peak=0;
    for(int i=0;i<MV;i++)if(sn[i]>peak)peak=sn[i];
    fprintf(vol,"%d,%d,%d,%.12g,%d",sw,N4,N0,a,peak);for(int i=0;i<BINS;i++)fprintf(vol,",%d",binsT[i]);fprintf(vol,"\n");
    if(sw%100==0){measure2(sw,0);report_measure(sw);fflush(diag);fflush(vol);}
    if(sw%200==0)binaryR(frames,sw);
 }
 assert(!fclose(vol)&&!fclose(diag)&&!fclose(frames)&&!fclose(lengthFile)&&!fflush(stdout));
 stR.seed=seed;stR.sw=last;stR.measure=draw;memcpy(stR.rg,s_,sizeof s_);captureR(&stR.w);
 FILE*save=openR(name,"state",1);assert(fwrite(&stR,sizeof stR,1,save)==1&&!fclose(save));
 loadR(&stR.w);counts fresh=countpart(NULL,N4,1);assert(!memcmp(&fresh,&total,sizeof fresh));
 fprintf(stderr,"OK %d %d %d %ld %ld\n",last,N4,N0,rs[0],rs[7]);return 0;
}
