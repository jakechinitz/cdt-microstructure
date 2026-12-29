typedef struct { long long x[9]; } counts;
static int paired;
static long long vetoes,escaped,returned;
static int nonlayer(counts x){return x.x[0]+x.x[1]+x.x[2]+x.x[4]>0;}
static counts total,precount,nextcount;
static double alpha,areas[3],ang[6],vols[6],L0,Lambda;
static int LAYER;static double DEL;
static int correcting,stage2,stage2ok;
static FILE *diag;
static void readangle(int l){
 FILE*f=fopen("angle.dat","r");assert(f);
 areas[0]=1;
 for(int j=0;j<=l;j++){
    assert(fscanf(f,"%lf%lf%lf",&alpha,&areas[1],&areas[2])==3);
    for(int k=0;k<6;k++)assert(fscanf(f,"%lf%lf",ang+k,vols+k)==2);
 }
 fclose(f);L0=5*acos(.25)/acos(-1.);Lambda=.8+log(2.)*(2-L0);
}
static int kindpiece(int *p,int (*s)[5]){
 int l=0,r=0;
 for(int i=0;i<5;i++){
  int z=0;
  for(int j=0;j<5;j++)if(i!=j){int v=raw(p[i],p[j]);assert(v!=9);s[i][j]=!!v;if(v)z=v;}
  l+=z<0;r+=z>0;
 }
 if(l>r){int q=l;l=r;r=q;}
 assert((l==1&&r>=1&&r<=4)||(l==2&&r>=2&&r<=3));
 return l==1?r-1:r+2;
}
static counts countpart(int (*A)[5],int n,int all){
 static u64 keys[65536];static unsigned used[65536],epoch;
 if(++epoch==0){memset(used,0,sizeof used);epoch=1;}
 assert(n<=6000);
 counts b={{0}};
 for(int i=0;i<n;i++){
   int *p=all?C[alive[i]]:A[i],s[5][5];
   int k=kindpiece(p,s);b.x[k]++;
   for(int j=0;j<3;j++)for(int m=j+1;m<4;m++)for(int u=m+1;u<5;u++){
     int q[3]={p[j],p[m],p[u]};u64 id=key(q,3);unsigned h=(id*0x9e3779b97f4a7c15ULL)>>48;
     while(used[h]==epoch&&keys[h]!=id)h=(h+1)&65535;
     if(used[h]!=epoch){used[h]=epoch;keys[h]=id;int a=s[j][m]+s[m][u]+s[j][u];assert(a<=2);b.x[6+a]++;}
   }
 }
 return b;
}
static double diffweight(counts h,double *vol,double *full){
 double n=0,z=0,v=0;
 for(int i=0;i<6;i++){n+=h.x[i];v+=h.x[i]*vols[i];z-=h.x[i]*(ang[i]-L0);}
 for(int i=1;i<=2;i++)z+=h.x[i+6]*(areas[i]-1.);
 double a=n-TG,b=v-TG;
 *vol=v;*full=log(2.)*(z-L0*n+h.x[6]+h.x[7]+h.x[8])-Lambda*v-EPS*b*b;
 return log(2.)*z-Lambda*(v-n)-EPS*(b*b-a*a);
}
static void before(int (*A)[5],int n){if(correcting)precount=countpart(A,n,0);}
static int testweight(int (*A)[5],int n){
 if(!correcting)return 1;
 counts b=countpart(A,n,0);
 for(int i=0;i<9;i++)nextcount.x[i]=total.x[i]+b.x[i]-precount.x[i];
 if(paired && nextcount.x[0]){vetoes++;return 0;}
 if(LAYER&&nonlayer(nextcount)){vetoes++;return 0;}
 if(DEL!=0){double q=-DEL*(nextcount.x[3]-total.x[3]);return q>=0||U()<exp(q);}
 double v,z;double dd=diffweight(nextcount,&v,&z)-diffweight(total,&v,&z);
 if(alpha==1.){assert(fabs(dd)<1.e-8);return 1;}
 stage2++;return dd>=0||U()<exp(dd);
}
static void commit_weight(void){if(correcting){if(nonlayer(total)!=nonlayer(nextcount)){
   if(nonlayer(nextcount))escaped++;else returned++;}
 total=nextcount;stage2ok++;}}
static void report_measure(int sw){
 counts fresh=countpart(NULL,N4,1);
 assert(!paired||!fresh.x[0]);assert(!memcmp(&fresh,&total,sizeof(counts)));
 assert(fresh.x[6]+fresh.x[7]+fresh.x[8]==2*N0+2*N4);
 double v,z;double diff=diffweight(fresh,&v,&z);z+=(K0-log(4.))*N0;
 assert(fabs(z-diff-(K0*N0-K4*N4-EPS*(N4-TG)*(N4-TG)))<1.e-7);
 assert(!nonlayer(fresh)); z-=DEL*fresh.x[3]; static double weight[MV];memset(weight,0,sizeof weight);double peak=0;
 for(int i=0;i<N4;i++){
    int s[5][5],*p=C[alive[i]];double w=vols[kindpiece(p,s)];
    for(int j=0;j<5;j++){weight[p[j]]+=w;peak=fmax(peak,weight[p[j]]);}
 }
 fprintf(diag,"%d,%.12g,%.12g,%.12g,%.12g,%d,%d",sw,v,z,diff,peak/v,stage2,stage2ok);
 for(int i=0;i<9;i++)fprintf(diag,",%lld",fresh.x[i]);
 fprintf(diag,"\n");
}
