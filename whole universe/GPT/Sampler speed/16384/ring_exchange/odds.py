from trial import *
def odds(name,s):
 if name!='longrun_k.h':return s
 h=(home/'large.h').read_text()
 h=h.replace('static void test_ring(void){',r'''
static int poolDownR(void){
 int n=0;Flip q;
 for(int a=0;a<N4;a++){
    int c=alive[a];
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
        int u=C[c][i],v=C[c][j];
        if(findBig(u,v,&q))n++;
    }
 }
 assert(n%4==0);return n/4;
}
static void test_ring(void){''')
 h=h.replace('deltaW\\n','deltaW,M,D,Z,P,logpool,logq\\n')
 h=h.replace('int id=0;',r'''int id=0;
 int M=0;char linebuf[500];
 while(fgets(linebuf,sizeof(linebuf),fil)){
     int xx,ff,kk;assert(sscanf(linebuf,"%d%d%d",&xx,&ff,&kk)==3);
     for(int i=0;i<ff+kk;i++)assert(fgets(linebuf,sizeof(linebuf),fil));
     M++;
 }
 rewind(fil);''')
 h=h.replace('Patch p;int y;',r'''Patch p;int y;
    int D=0,Z=0,P=0;
    double logpool=0,logq=0;
    for(int a=0;a<MV;a++)if(a!=x&&!adj(a,x)&&subdivided(a,&p))D++;''')
 h=h.replace('assert(y<MV);','assert(y<MV);P=countSpatial(p);')
 h=h.replace('if(flip(q,0)){savedR',r'''int down=poolDownR();
          if(flip(q,0)){
             int up=countParent(q);
             logpool+=log((double)down/up);
             fprintf(stderr,"path %d i %d D %d U %d\n",id,h,down,up);
             savedR''')
 h=h.replace('printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.12g\\n",id++',r'''if(ok){
       for(int i=0;i<MV;i++)if(i!=x&&raw(x,i)==0)Z++;
       logq=logpool+log((double)M*D/(Z*P));
    }
    printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.12g,%d,%d,%d,%d,%.12g,%.12g\n",id++''')
 h=h.replace('peakR(),w-W);','peakR(),w-W,M,D,Z,P,logpool,logq);')
 s=s.replace('int main(int argc,char**argv){',h+'\nint main(int argc,char**argv){')
 s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);test_ring();return 0;\n char part[300]')
 assert s.count('test_ring();')==1
 return s
if __name__=='__main__':
 for engine in ['whole10','simple10']:
    sub=home/('odds'+engine)
    compile_tree(sub,here/engine,odds)
    for t in times[:2]:
        f=home/str(t);new=f/'odds'
        save(new/'input.state',(f/'input.state').read_bytes())
        save(new/'cases.txt',(f/'canon.txt').read_bytes())
        run(sub,new)
        print((new/(sub.name+'.csv')).read_text(),flush=True)
        if engine=='simple10':
            for ext in ['csv','log']:assert (new/('oddswhole10.'+ext)).read_bytes()==(new/('oddssimple10.'+ext)).read_bytes()
