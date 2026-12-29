// Every traced path has a particular reversed trace of the same pattern probability.
// Vertex IDs are recycled in stack order. The intermediate configurations are not samples.
typedef struct {int x,y,h,s,lift;} Operation;
static Operation pool[2*MV];
static FILE *batches;
static int testing;
static int choices(int s,Operation *inverse){
 int n=0,found=0;
 if(s&&!nv)return 0;
 for(int x=0;x<MV;x++)if(sn[x]){
    for(int h=-1;h<=1;h+=2){
        int y=s?vfre[nv-1]:only(x,h);
        if(y<0)continue;
        reset_();
        if(s?plan_splitC(x,y,h):plan_joinC(x,y,h)){
            pool[n++]=(Operation){x,y,h,s,s?0:WW(x,y)};
            if(inverse&&inverse->x==x&&inverse->y==y&&inverse->h==h)found++;
        }
    }
 }
 reset_();if(inverse)assert(found==1);
 return n;
}
// Preserve counters of standard single moves.
static int change(Operation p,int back){
 int s=p.s^back;
 long long a=trialsC[s],b=candidateC[s],c=passC[s],d0=okC[s],e=directC[s];
 if(s)assert(nv&&vfre[nv-1]==p.y);
 int ok=contactC(p.x,p.y,p.h,s,1);reset_();
 // Resolving normally fixes the new vertex's lift to x. On rollback
 // restore its old coordinate as well, so every stored edge matches.
 if(ok&&back&&s&&p.lift){
    static int seen[MV],epoch;
    ++epoch;int y=p.y;
    for(int i=0;i<sn[y];i++)for(int j=0;j<5;j++){
       int z=C[st[y][i]][j];if(z==y||seen[z]==epoch)continue;
       seen[z]=epoch;int pair[2]={y,z};H *a=fnd(key(pair,2));assert(a);
       a->w+=y<z?-p.lift:p.lift;
    }
    assert(WW(p.x,y)==p.lift);
 }
 trialsC[s]=a;candidateC[s]=b;passC[s]=c;okC[s]=d0;directC[s]=e;
 return ok;
}
static int batch(int sw){
 int n0=N0,m0=N4,was=nonlayer(total),stage=stage2ok;
 long long ea=escaped,ra=returned;
 FILE *saved=events;events=NULL;
 counts savedcount=total;
 int k=RI(4),first=RI(2),size=k<2?2:k+1;
 // 2: SP/PS, 3: SPS/PSP, 4: SSPP/PPSS.
 int f[4]={0},b[4]={0},j=0,ns=0;
 Operation path[4]={{0}};double q=0;
 u64 begin[2],end[2],check[2];digest(begin);
 for(j=0;j<size;j++){
    int s=first^(size==4?j/2:(j%2));
    f[j]=choices(s,NULL);if(!f[j])break;
    Operation p=pool[RI(f[j])];
    if(j&&p.x==path[j-1].x)break;
    if(!change(p,0))break;
    path[j]=p;
    b[j]=choices(!s,&p);
    q+=log((double)f[j]/b[j]);ns+=s;
 }
 int n1=N0,m1=N4,now=nonlayer(total);assert(n1==n0+2*ns-j);
 double z=K0*(n1-n0)-K4*(m1-m0)-EPS*((double)(m1-TG)*(m1-TG)-(double)(m0-TG)*(m0-TG));
 digest(end);
 int accept=j==size&&U()<exp(fmin(0.,z+q));
 int different=memcmp(begin,end,sizeof(begin))!=0;
 if(!accept||testing){
    double reverse=0;
    for(int i=j-1;i>=0;i--){
        Operation p=path[i];
        if(testing)assert(choices(!p.s,&p)==b[i]);
        assert(change(p,1));
        if(testing)assert(choices(p.s,&p)==f[i]);
        reverse+=log((double)b[i]/f[i]);
    }
    digest(check);
    assert(fabs(q+reverse)<1.e-11);
    assert(N0==n0&&N4==m0&&!memcmp(&savedcount,&total,sizeof(counts))&&!memcmp(begin,check,sizeof(begin)));
    if(accept){
        for(int i=0;i<size;i++)assert(change(path[i],0));
        digest(check);assert(N0==n1&&N4==m1&&!memcmp(end,check,sizeof(end)));
    }
 }
 escaped=ea+(accept&&!was&&now);returned=ra+(accept&&was&&!now);
 stage2ok=stage+accept;events=saved;
 if(!batches)return accept;
 fprintf(batches,"%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.16g,%.16g,%d,%d",sw,size,first,j,n0,m0,n1,m1,was,now,different,z,q,accept,testing);
 for(int i=0;i<4;i++)fprintf(batches,",%d,%d",f[i],b[i]);
 fprintf(batches,"\n");
 return accept;
}
