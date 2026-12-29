from pathlib import Path
import subprocess,sys
src=Path('../Local mixing/probe.c').read_text().split('\n',1)[1].split('int main')[0]
f=Path('read_seed.h')
if not f.exists():f.write_text(src)
assert f.read_text()==src
for name in ['test','job']:
    subprocess.run([sys.argv[1],'cc','-O3','-march=native',name+'.c','-o',name+'.exe'],check=True)
