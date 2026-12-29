from whole_probe import compile_tree,suite,here,save,os,sp,sys
from verify import previous,expand
def edit(name,s):
 if name=='longrun_k.h':
  test=(here/'whole_block_fast.h').read_text()
  test=test[:test.index('static void verify_block')]+r'''
static int spot(int x,int avoid,Patch*p){
 for(int i=sn[x]-1;i>=0;i--){
   int c=st[x][i];if(has(c,avoid))continue;
   for(int j=0;j<5;j++){
     if(spatialBase(c,j,vfre[nv-1],p)&&p->tips[0]!=avoid&&p->tips[1]!=avoid)return 1;
   }
 }
 return 0;
}
static void verify_block(void){
 int bins[BINS];phaseR(bins);digest(baseline);
 int x=-1,u=-1,h=0,changed=0,edges=0,legal=0;
 static int tag[MV];
 for(int v=0;v<MV&&x<0;v++)for(int i=0;i<sn[v]&&x<0;i++){
    int c=st[v][i];Patch p;
    for(int j=0;j<5&&x<0;j++){
       int side=C[c][j];
       if(side==v||tag[side]==v+1)continue;
       tag[side]=v+1;edges++;
       for(int l=-1;l<=1;l+=2){
          if(!reversible_block(v,side,l,c,&changed))continue;
          legal++;
          if(!spot(v,side,&p))continue;
          x=v;u=side;h=l;break;
       }
    }
 }
 fprintf(stderr,"edges=%d legal=%d\n",edges,legal);
''' + test[test.index(' fprintf(stderr,"selected'):]
  test=test.replace('find_tip(x,&p)','spot(x,u,&p)').replace('while(N4+6<=TG)','while(N4+6<=TG&&sn[x]<1300)').replace('sn[x]==initial+3*added','sn[x]>=initial+3*added')
  s=s.replace('int main(int argc,char**argv){',test+'\nint main(int argc,char**argv){')
  s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);verify_block();return 0;\n char part[300]')
  assert s.count('verify_block();')==1
 return s
if __name__=='__main__':
 sub=here/'spokeWhole10'
 compile_tree(sub,here/'whole10',edit)
 env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')}
 start=int(sys.argv[1])
 out=suite/('spoke'+str(start))
 save(out/'angle.dat',(here/'angle.dat').read_bytes())
 save(out/'input.state',expand(previous(10,'even',start).read_bytes(),10))
 args=[str(sub/'native.exe'),'unused','unused','137','1e9','0','16384','1','input.state']
 p=sp.run(args,cwd=out,env=env,capture_output=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 print(p.returncode,p.stderr.decode(),flush=True)
 save(out/'block.log',p.stderr)
 p.check_returncode()
 save(out/'pass.txt',b'passed\n')
