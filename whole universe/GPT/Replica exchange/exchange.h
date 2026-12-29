// Whole signed geometries, independent of the slot assigned to a walker.
enum { RCOUNT=5, BINS=10, MAXFRAME=6000 };
typedef struct {
 int n,m,fv[MV],a[MAXFRAME][25],v[BINS],bad;
 counts geom;
 u64 hash[2];
 double amp;
} Web;
static Web saved[RCOUNT],tmp;
static int gcdR(int a,int b){while(b){int x=a%b;a=b;b=x;}return a;}
static double phaseR(int* v){
 static int ht[MAXFRAME],q[MAXFRAME];
 assert(N4<=MAXFRAME&&N4>0);reset_();
 for(int j=0;j<N4;j++)ht[j]=999999;
 int tail=1,D0=0;ht[0]=0;q[0]=0;
 for(int a=0;a<tail;a++){
    int u=q[a],i=alive[u],*p=C[i],s[5];assert(signs(p,s));
    for(int k=0;k<5;k++){
       int f[4],l=0,c=0;
       for(int j=0;j<5;j++)if(j!=k){f[l++]=p[j];c+=s[j]==s[k];}
       H*g=fnd(key(f,4));assert(g&&g->c==2);
       int r=apos[g->x^i],h=ht[u]+(c?0:s[k]);
       if(ht[r]==999999){ht[r]=h;q[tail++]=r;}
       else D0=gcdR(D0,abs(h-ht[r]));
    }
 }
 assert(tail==N4&&D0==BINS);
 memset(v,0,sizeof(int)*BINS);
 for(int i=0;i<N4;i++)v[(ht[i]%BINS+BINS)%BINS]++;
 double a=0,b=0;
 for(int i=0;i<BINS;i++){double z=2*acos(-1.)*i/BINS;a+=v[i]*cos(z);b+=v[i]*sin(z);}
 return hypot(a,b)/N4;
}
static void captureR(Web*w){
 w->amp=phaseR(w->v);
 w->n=N0;w->m=N4;w->geom=total;w->bad=nonlayer(total);
 assert(nv+N0==MV&&!total.x[0]);
 memcpy(w->fv,vfre,nv*sizeof(int));digest(w->hash);
 for(int i=0;i<N4;i++){
   int *p=C[alive[i]],*a=w->a[i],l=5;
   memcpy(a,p,20);
   for(int j=0;j<5;j++)for(int k=j+1;k<5;k++){
       a[l]=raw(p[j],p[k]);a[l+10]=WW(p[j],p[k]);l++;
   }
 }
}
static void loadR(const Web*w){
 reset_();
 while(N4)delc(alive[N4-1]);
 assert(N0==0&&nfre==MC);
 for(int i=0;i<w->m;i++){
   const int *a=w->a[i];np=0;
   for(int j=0;j<5;j++)for(int k=j+1;k<5;k++){
       int l=np+5;setp(a[j],a[k],a[l]);pw[np-1]=a[l+10];
   }
   addc(a);np=0;
 }
 assert(N0==w->n&&N4==w->m);nv=MV-N0;memcpy(vfre,w->fv,nv*sizeof(int));
 total=w->geom;
 u64 h[2];digest(h);assert(!memcmp(w->hash,h,sizeof(h)));
}
static double biasR(int j,double a){
 static const double c[]={.05,.21,0.,.45,.61};
 if(j==2)return 0.;
 double z=(a-c[j])/.105;
 return .5*z*z;
}
static void sweepR(int sw){
 for(int j=0;j<TG;j++){
   surgery_sweep=sw;surgery_index=j;
   int r=RI(48);
   if(r<4)tent_step();else if(r<8)extra(1);else if(r<14)extra(2);else if(r<16)attemptC();else step();
 }
}
static void binaryR(FILE*f,int sw){
 int head[2]={sw,N4};assert(fwrite(head,4,2,f)==2);
 for(int b=0;b<N4;b++){
   int *p=C[alive[b]],j=5;short a[15];for(int k=0;k<5;k++)a[k]=p[k];
   for(int k=0;k<5;k++)for(int l=k+1;l<5;l++)a[j++]=raw(p[k],p[l]);
   assert(fwrite(a,2,15,f)==15);
 }
}
static FILE*openR(char*name,char*ext,int binary){
 char file[250];sprintf(file,"%s.%s",name,ext);FILE*f=fopen(file,binary?"wbx":"wx");assert(f);return f;
}
int main(int argc,char**argv){
 assert(argc==6);
 char*name=argv[1];int seedR=atoi(argv[3]),blocks=atoi(argv[4]),replay=atoi(argv[5]);assert(blocks>0&&!(blocks%2));
 strictPeriod=FIX=0;paired=1;TG=1024;
 s_[0]^=seedR*0x9e3779b97f4a7c15ULL;draw=seedR;EPS=.02;
 readangle(1);assert(alpha==1.);K0=log(4.);K4=.8;
 for(int j=0;j<99;j++)R();init();loadweb(argv[2]);
 nv=0;for(int j=MV-1;j>=0;j--)if(!sn[j])vfre[nv++]=j;
 total=countpart(NULL,N4,1);correcting=1;
 FILE*tr=openR(name,"bin",1),*local=openR(name,"local",0),*swaps=openR(name,"swaps",0),*frames=openR(name,"frames",0);
 diag=openR(name,"geom",0);lengthFile=openR(name,"lengths",0);
 events=NULL;batches=NULL;
 puts("sweep,N4,N0,peak,top,share,density,concentration,distance,noninteger,accepted,splits,merges,sreject,mreject,ordinary_long,ordinary_short");
 fprintf(local,"round,slot,walker,old,trial,logratio,u,take\n");
 fprintf(swaps,"round,left,x,y,a,b,logratio,u,take\n");
 fprintf(frames,"round,slot,walker,A,n,m,bad,b0,b1,b2,b3,b4,b5,b6,b7,b8,b9\n");
 int who[RCOUNT]={0,1,2,3,4};
 for(int j=0;j<RCOUNT;j++)captureR(saved+j);
 clock_t start=clock();
 for(int t=0;t<=blocks;t++){
   int sw=10*t;
   if(t&&replay){
     for(int i=sw-9;i<=sw;i++){sweepR(i);if(!(i%2))batch(i);}
     captureR(saved+2);
   }else if(t){
     for(int j=0;j<RCOUNT;j++){
       int w=who[j];Web*o=saved+w;
       loadR(o);
       // Palindromic inner kernel, leaving the original weight reversible.
       for(int i=sw-9;i<=sw;i+=2){sweepR(i);batch(i);sweepR(i+1);}
       captureR(&tmp);
       double z=biasR(j,o->amp)-biasR(j,tmp.amp),u=U();int ok=u<exp(fmin(0.,z));
       fprintf(local,"%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%d\n",t,j,w,o->amp,tmp.amp,z,u,ok);
       if(ok)*o=tmp;
     }
     for(int j=(t-1)%2;j+1<RCOUNT;j+=2){
       int x=who[j],y=who[j+1];double a=saved[x].amp,b=saved[y].amp;
       double z=biasR(j,a)+biasR(j+1,b)-biasR(j,b)-biasR(j+1,a);
       double u=U();int ok=u<exp(fmin(0.,z));
       fprintf(swaps,"%d,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%d\n",t,j,x,y,a,b,z,u,ok);
       if(ok){who[j]=y;who[j+1]=x;}
     }
     loadR(saved+who[2]);
   }
   for(int j=0;j<RCOUNT;j++){
     Web*x=saved+who[j];fprintf(frames,"%d,%d,%d,%.17g,%d,%d,%d",t,j,who[j],x->amp,x->n,x->m,x->bad);
     for(int i=0;i<BINS;i++)fprintf(frames,",%d",x->v[i]);fprintf(frames,"\n");
   }
   measure2(sw,0);report_measure(sw);if(t&&!(t%2))binaryR(tr,sw);
   if(t==0||t==blocks)save2(name,sw);
   if(t%10==0){fflush(frames);fprintf(stderr,"%d,%.6f\n",sw,(double)(clock()-start)/CLOCKS_PER_SEC);}
 }
 fclose(local);fclose(swaps);fclose(tr);fclose(frames);fclose(diag);fclose(lengthFile);return 0;
}
