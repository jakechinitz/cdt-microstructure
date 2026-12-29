// The paired proposal. xy is a spatial diagonal, a is its opposite triangle.
typedef struct{int a[3],xy[2],tip[2],bin[2];} Space;
typedef struct{Space s; Flip t;} Duo;
static int matchS(int *f,int up,Space *s){
 int k=up?3:2,n=up?4:6,o[6],m=0,z[5];
 H*h=fnd(key(f,k));if(!h||h->c!=n)return 0;
 if(raw(f[0],f[1])||(up&&(raw(f[0],f[2])||raw(f[1],f[2]))))return 0;
 if(star(f,k,o,n)!=n)return 0;
 s->tip[0]=s->tip[1]=-1;
 for(int i=0;i<n;i++){
   int nt=0;
   for(int j=0;j<5;j++){
     int u=C[o[i]][j];if(u==f[0]||u==f[1]||(up&&u==f[2]))continue;
     int t=raw(u,f[0]);
     if(t){
       int b=t<0;nt++;
       if(s->tip[b]>=0&&(s->tip[b]!=u||s->bin[b]!=interval[o[i]]))return 0;
       s->tip[b]=u;s->bin[b]=interval[o[i]];
     }else{
       int r=0;while(r<m&&z[r]!=u)r++;
       if(r==m){if(m>=5-k)return 0;z[m++]=u;}
     }
   }
   if(nt!=1)return 0;
 }
 if(m!=5-k||s->tip[0]<0||s->tip[1]<0||s->bin[0]!=(s->bin[1]+1)%10)return 0;
 memcpy(s->a,up?f:z,12);memcpy(s->xy,up?z:f,8);
 srt(s->a,3);srt(s->xy,2);
 if(up?adj(s->xy[0],s->xy[1]):fnd(key(s->a,3))!=NULL)return 0;
 for(int i=0;i<5;i++){
   int v=i<3?s->a[i]:s->xy[i-3];
   if(raw(s->tip[0],v)!=1||raw(s->tip[1],v)!=-1)return 0;
   for(int j=0;j<i;j++)if(!(up&&j==3)&&raw(j<3?s->a[j]:s->xy[0],v))return 0;
 }
 return 1;
}
static int changeS(Space s,int up){
 int small[4][5],big[6][5];
 for(int b=0;b<2;b++){
   for(int i=0;i<2;i++){
     int *p=small[2*b+i];memcpy(p,s.a,12);p[3]=s.xy[i];p[4]=s.tip[b];
   }
   for(int i=0;i<3;i++){
     int *p=big[3*b+i];memcpy(p,s.xy,8);p[2]=s.a[i];p[3]=s.a[(i+1)%3];p[4]=s.tip[b];
   }
 }
 reset_();no=up?4:6;nn_=10-no;
 memcpy(old_,up?small:big,no*20);memcpy(nw,up?big:small,nn_*20);
 if(up){setp(s.xy[0],s.xy[1],0);pw[0]=WW(s.xy[0],s.a[0])+WW(s.a[0],s.xy[1]);}
 int ok=doit(1.);np=0;
 int n=ok?nn_:no;
 for(int i=0;i<n;i++)interval[alive[N4-n+i]]=s.bin[2*i/n];
 return ok;
}
static int compatible(Space s,Flip t){
 if(t.bin!=s.bin[0]&&t.bin!=s.bin[1])return 0;
 int a[]={s.a[0],s.a[1],s.a[2],s.xy[0],s.xy[1],s.tip[0],s.tip[1]};
 int b[]={t.x,t.y,t.f[0],t.f[1],t.f[2],t.f[3]},m=0,u=0,v=0;
 for(int i=0;i<7;i++)for(int j=0;j<6;j++)if(a[i]==b[j]){m++;u+=i==3||i==4;v+=j<2;}
 return m<=3&&u<2&&v<2;
}
static int present(Duo d,int big){
 Space s;Flip t;
 if(!matchS(big?d.s.xy:d.s.a,!big,&s)||memcmp(&s,&d.s,sizeof(s)))return 0;
 if(big)return findBig(d.t.x,d.t.y,&t)&&equalF(t,d.t);
 int c[2];if(star(d.t.f,4,c,2)!=2)return 0;
 for(int i=0;i<5;i++)if(C[c[0]][i]==d.t.x||C[c[0]][i]==d.t.y)return findSmall(c[0],i,&t)&&equalF(t,d.t);
 return 0;
}
static int moveD(Duo d,int up){
 if(up){
   if(!flip(d.t,1))return 0;
   if(!changeS(d.s,1)){assert(flip(d.t,0));return 0;}
 }else{
   if(!changeS(d.s,0))return 0;
   if(!flip(d.t,0)){assert(changeS(d.s,1));return 0;}
 }
 return 1;
}
static void pickFace(int *f,int k){
 int *p=C[alive[RI(N4)]],i=RI(5),j=RI(4);if(j>=i)j++;
 if(k==2){f[0]=p[i];f[1]=p[j];}
 else for(int r=0;r<5;r++)if(r!=i&&r!=j)*f++=p[r];
}
#define KS 320
#define KT 96
// Count all compatible draws, retaining repeated hits. Reverse marks one slot in each bank.
static int bank(Duo *d,int reverse){
 Space s[KS];Flip t[KT];int a=0,b=0,h=0,f[2];
 if(reverse){s[a++]=d->s;t[b++]=d->t;}
 for(int i=reverse;i<KS;i++){pickFace(f,2);a+=matchS(f,0,&s[a]);}
 if(!a)return 0;
 for(int i=reverse;i<KT;i++){pickFace(f,2);b+=findBig(f[0],f[1],&t[b]);}
 for(int i=0;i<a;i++)for(int j=0;j<b;j++)if(compatible(s[i],t[j])){
    h++;if(!reverse&&!RI(h)){d->s=s[i];d->t=t[j];}
 }
 return h;
}
static int recvD(Duo*d){
 for(int k=0;k<8;k++){
   int ok=0,f[3];
   for(int r=0;r<160;r++){pickFace(f,3);if(matchS(f,1,&d->s)){ok=1;break;}}
   if(ok&&offered(&d->t)&&compatible(d->s,d->t))return 1;
 }
 return 0;
}
static void deltaD(Duo d,int n){
 binsT[d.s.bin[0]]+=n;binsT[d.s.bin[1]]+=n;binsT[d.t.bin]+=2*n;
}
static void dumpD(Duo d){
 for(int i=0;i<3;i++)printf(",%d",d.s.a[i]);
 for(int i=0;i<2;i++)printf(",%d",d.s.xy[i]);
 for(int i=0;i<2;i++)printf(",%d",d.s.tip[i]);
 printf(",%d,%d",d.t.x,d.t.y);
 for(int i=0;i<4;i++)printf(",%d",d.t.f[i]);
 printf(",%d,%d",d.s.bin[0],d.t.bin);
}
static void couple(int qa){
 Duo a,b;u64 start[2],parent[2],end[2],test[2];hits[0]++;
 int h=bank(&a,0);if(!h)return;hits[1]++;
 if(qa)digest(start);
 if(!moveD(a,0)){hits[2]++;return;}
 assert(present(a,0));
 if(qa)digest(parent);
 if(recvD(&b)){
    hits[3]++;
    int sep=abs(a.s.bin[0]-b.s.bin[0]);
    if(sep>1&&sep<9){
       hits[4]++;
       if(moveD(b,1)){
          hits[5]++;assert(present(b,1));
          int g=bank(&b,1);assert(g>0);
          deltaD(a,-1);deltaD(b,1);
          if(qa){
            checkLabels();digest(end);
            assert(moveD(b,0));digest(test);assert(!memcmp(test,parent,16));
            assert(moveD(a,1)&&present(a,1));digest(test);assert(!memcmp(test,start,16));
            assert(moveD(a,0)&&moveD(b,1));digest(test);assert(!memcmp(test,end,16));
          }
          if(U()*g<h){
             hits[6]++;
             if(qa){printf("Q,%d,%d",h,g);dumpD(a);dumpD(b);puts("");}
             return;
          }
          hits[7]++;assert(moveD(b,0));deltaD(b,-1);deltaD(a,1);
       }
    }
 }
 assert(moveD(a,1));
 if(qa){digest(test);assert(!memcmp(test,start,16));}
}
