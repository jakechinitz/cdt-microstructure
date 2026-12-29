// Test code only. Fingerprint signs excluding pure lift gauge.
static void fingerprint(u64 *out){
 u64 z=0,s=0;
 for(int i=0;i<N4;i++){
    int p[5];memcpy(p,C[alive[i]],20);srt(p,5);
    u64 h=1;
    for(int j=0;j<5;j++){
      h=1000003*h+p[j];for(int k=0;k<j;k++)h=53*h+raw(p[k],p[j])+2;
    }
    z+=h;s+=h*h;
 }
 out[0]=z;out[1]=s;
}
static int roundtripC(void){
 int x=C[alive[RI(N4)]][RI(5)],split=RI(2),h=RI(2)?1:-1;
 int y=split?(nv?vfre[nv-1]:-1):only(x,h);
 if(y<0||(split&&!nonlayer(total)))return 0;
 u64 a[2],b[2];fingerprint(a);counts prev=total;
 int ok=contactC(x,y,h,split,0);np=0;
 if(!ok)return 0;
 double p=lastRatio;
 assert(contactC(x,y,h,!split,1));np=0;assert(fabs(lastRatio*p-1)<1.e-8);
 fingerprint(b);assert(!memcmp(a,b,16)&&!memcmp(&prev,&total,sizeof(counts))&&wit_ok());
 assert(contactC(x,y,h,split,1));np=0;roundC++;return 1;
}
static int witnessC(int level,char*name){
 u64 a[2],b[2];fingerprint(a);counts prev=total;
 int neg=level==-2;
 int x=neg?4:4,y=9;
 int ok=contactC(x,y,1,0,1);np=0;
 fprintf(stderr,"first %d planned %lld guard_short %ld ratio %.15g\n",ok,candidateC[0],um,lastRatio);
 if(neg){assert(!ok&&um==1);fingerprint(b);assert(!memcmp(a,b,16));return 0;}
 assert(ok);double p=lastRatio;save2(name,1);measure2(1,1);report_measure(1);
 assert(contactC(x,y,1,1,1));np=0;
 fprintf(stderr,"back %.16g\n",lastRatio);assert(fabs(p*lastRatio-1)<1.e-9);
 fingerprint(b);assert(!memcmp(a,b,16)&&!memcmp(&prev,&total,sizeof(counts)));
 save2(name,2);measure2(2,2);report_measure(2);return 0;
}
