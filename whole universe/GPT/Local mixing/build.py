from pathlib import Path
import sys,subprocess
base=Path('../Fixed time geometry/monitor.c').read_text()
prefix=base.split('int main(int argc')[0]
p=Path('monitor_head.h')
if not p.exists():p.write_text(prefix)
assert p.read_text()==prefix
for x in sys.argv[2:]:
    subprocess.run([sys.argv[1],'cc','-O3','-march=native',x+'.c','-o',x+'.exe'],check=True)
