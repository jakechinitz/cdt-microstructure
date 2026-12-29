// Exact shortest closed walk of winding +/-1 through each vertex.
// Labels on a spanning tree may be nonzero. Retain all lifts reached.
static FILE* lengthFile;
static int strictPeriod;
typedef struct {int to,step;} LEdge;
typedef struct {int x,height,d,next;} LVisit;
static void lengths(int sw){
 static int ids[MV],dense[MV],head[MV+1],last[MV],first[MV];
 static LEdge edges[20*MC];
 static LVisit queue[30*MV];
 int n=0,k=0;
 for(int i=0;i<MV;i++)if(sn[i]){ids[n]=i;dense[i]=n++;}
 assert(n==N0);
 for(int a=0;a<n;a++)last[a]=-1;
 for(int a=0;a<n;a++){
   int x=ids[a];head[a]=k;
   for(int b=0;b<sn[x];b++)for(int c=0;c<5;c++){
     int y=C[st[x][b]][c],z=dense[y];
     if(z==a||last[z]==a)continue;
     last[z]=a;assert(k<20*MC);
     edges[k++]=(LEdge){z,WW(x,y)};
   }
 }
 head[n]=k;
 fprintf(lengthFile,"%d,%d",sw,n);
 for(int a=0;a<n;a++){
   memset(first,-1,n*sizeof *first);first[a]=0;queue[0]=(LVisit){a,0,0,-1};
   int tail=1,len=0;
   for(int j=0;j<tail&&!len;j++){
     int x=queue[j].x;
     for(int b=head[x];b<head[x+1];b++){
       int y=edges[b].to,z=queue[j].height+edges[b].step;
       if(y==a&&abs(z)==1){len=queue[j].d+1;break;}
       int p=first[y];while(p>=0&&queue[p].height!=z)p=queue[p].next;
       if(p>=0)continue;
       assert(tail<30*MV);
       queue[tail]=(LVisit){y,z,queue[j].d+1,first[y]};first[y]=tail++;
     }
   }
   assert(len>=3);fprintf(lengthFile,",%d",len);
 }
 fprintf(lengthFile,"\n");fflush(lengthFile);
}
