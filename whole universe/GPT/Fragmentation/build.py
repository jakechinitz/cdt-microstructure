from pathlib import Path
import subprocess,sys
old=Path('../Block size screen')
def put(name,s):
    p=Path(name)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
for fn in ['angle.dat','correct.h']:put(fn,(old/fn).read_text())
kernel=(old/'scan_kernel.h').read_text().replace('ROLLBACK_EDGES 2400','ROLLBACK_EDGES 11000').replace('#define CAP 240','#define CAP 1024').replace('[400][5]','[1024][5]').replace('[800][5]','[2048][5]').replace('cs[400]','cs[1024]')
put('scan_kernel.h',kernel)
src=(old/'scan.c').read_text().replace('B[400][5]','B[1024][5]').replace('n>400','n>1024')
src=src.replace('measure2(i,acc);report_measure(i);','measure2(i,acc);report_measure(i);if(save&&i%200==0)save2(argv[7],i);')
src=src.replace('if(save)save2(argv[7],i);','if(save&&i%200)save2(argv[7],i);')
assert 'if(save&&i%200==0)' in src and 'if(save&&i%200)' in src
put('screen.c',src)
subprocess.run([sys.argv[1],'cc','-O3','-march=native','screen.c','-o','screen.exe'],check=True)
