// Whole signed geometries, independent of the slot assigned to a walker.
enum { RCOUNT=5, BINS=20, MAXFRAME=6000 };
typedef struct {
 int n,m,fv[MV],a[MAXFRAME][25],v[BINS],bad;
 counts geom;
 u64 hash[2];
 double amp;
} Web;
static Web saved[RCOUNT],tmp;
static int gcdR(int a,int b){while(b){int x=a%b;a=b;b=x;}return a;}
static int interval[MC];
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
 for(int i=0;i<N4;i++){interval[alive[i]]=(ht[i]%BINS+BINS)%BINS;v[interval[alive[i]]]++;}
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
