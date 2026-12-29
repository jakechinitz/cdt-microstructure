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
 np=0;fclose(w);fclose(f);if(strictPeriod)assert(has_loop());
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
