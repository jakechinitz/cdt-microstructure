from pathlib import Path
import sys,subprocess
src=Path('../Counting control')
def put(f,s):
    p=Path(f)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
for f in ['angle.dat','scan_kernel.h']:put(f,(src/f).read_text())
s=(src/'correct.h').read_text()
s='''static int paired;
static long long vetoes,escaped,returned;
static int nonlayer(counts x){return x.x[0]+x.x[1]+x.x[2]+x.x[4]>0;}
'''+s.replace(' double v,z;double dd=', ''' if(paired && nextcount.x[0]){vetoes++;return 0;}
 double v,z;double dd=''').replace('total=nextcount;stage2ok++;','''if(nonlayer(total)!=nonlayer(nextcount)){
   if(nonlayer(nextcount))escaped++;else returned++;}
 total=nextcount;stage2ok++;''').replace('assert(!memcmp','assert(!paired||!fresh.x[0]);assert(!memcmp')
# counts is declared by the first line of the copied header.
r=s.splitlines()
assert r[3].startswith('typedef struct')
r.insert(0,r.pop(3))
put('correct.h','\n'.join(r)+'\n')
s=(src/'control.c').read_text().replace('argc==13','argc==14').replace('FIX=10;TG=', 'paired=atoi(argv[13]);FIX=10;TG=').replace('i,elapsed,na[2],ny[2],changed[2],dn[2]);','i,elapsed,na[2],ny[2],changed[2],dn[2],vetoes,escaped,returned);').replace('%.5f,%d,%d,%d,%d\\n','%.5f,%d,%d,%d,%d,%lld,%lld,%lld\\n')
assert 'vetoes++;' in Path('correct.h').read_text() and '%lld,%lld,%lld' in s.split('elapsed=(double)')[-1]
put('paired.c',s)
subprocess.run([sys.argv[1],'cc','-O3','-march=native','paired.c','-o','paired.exe'],check=True)
