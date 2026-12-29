"""Cross-check block decisions on both sides of the 1024 threshold, with no sweeps."""
from whole_probe import compile_tree,suite,here,save,os,sp,sys
from verify import previous,expand
import json
body=r'''
static void arrow_audit(void){
 static int tag[MV];int peak=0,attempts=0,accepts=0,high=0,yes=0;
 int bins[BINS];phaseR(bins);
 counts orig=total;u64 a[2],b[2];digest(a);
 for(int x=0;x<MV;x++){
   if(sn[x]>peak)peak=sn[x];
   for(int j=0;j<sn[x];j++){
    int c=st[x][j];
    for(int q=0;q<5;q++){
      int u=C[c][q];if(x==u||tag[u]==x+1)continue;tag[u]=x+1;
      for(int h=-1;h<=1;h+=2){
         reset_();attempts++;high+=sn[x]>1024;
         int ok=BLOCKCALL;
         if(ok){
           reset_();accepts++;yes+=sn[x]>1024;
           fprintf(stderr,"accept %d %d %d\n",x,u,h);
           assert(BLOCKCALL);reset_();
         }
      }
    }
   }
 }
 reset_();digest(b);assert(!memcmp(a,b,16)&&!memcmp(&total,&orig,sizeof(counts)));
 fprintf(stderr,"peak=%d attempts=%d accepted=%d high=%d high_accepted=%d paired_vetoes=%lld\n",peak,attempts,accepts,high,yes,vetoes);
}
'''
def test(e):
 def edit(name,s):
  if name=='longrun_k.h':
   code=body.replace('BLOCKCALL','block(x,u,h,c)' if e=='whole' else 'block(x,u,h)')
   s=s.replace('int main(int argc,char**argv){',code+'\nint main(int argc,char**argv){')
   s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);arrow_audit();return 0;\n char part[300]')
   assert s.count('arrow_audit();')==1
  return s
 sub=here/('auditArrow'+e+'10')
 compile_tree(sub,here/(e+'10'),edit)
 env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')}
 out=suite/'arrows'
 save(out/'angle.dat',(here/'angle.dat').read_bytes())
 result={}
 for t in [88800,800,24000,48000,64800,80800]:
  save(out/(str(t)+'.state'),expand(previous(10,'even',t).read_bytes(),10))
  args=[str(sub/'native.exe'),'unused','unused','137','1e9','0','8192','1',str(t)+'.state']
  log=out/(e+str(t)+'.log')
  if not log.exists():
   p=sp.run(args,cwd=out,env=env,capture_output=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
   p.check_returncode()
   save(log,p.stderr)
  lines=log.read_text().strip().splitlines()
  print(t,lines[-1],flush=True)
  result[t]=[lines[:-1],lines[-1].split(' paired_vetoes=')[0]]
 return result
if __name__=='__main__':
 a=test('whole');b=test('simple');assert a==b
 save(suite/'arrows'/'comparison.json',json.dumps(a,indent=1).encode())
