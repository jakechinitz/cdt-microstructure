from pathlib import Path
import sys,subprocess
prev=Path('../Volume transfer')
def put(name,data):
    p=Path(name)
    if not p.exists():p.write_text(data)
    assert p.read_text()==data
for f in ('length.h','start.h','batch.h','angle.dat','exchange.h'):put(f,(prev/f).read_text())
put('pair.c',Path('../Replica exchange/ladder.c').read_text()+'\n#include "timeflip.h"\n#include "pair.h"\n#include "driver.h"\n')
put('timeflip.h',(prev/'transfer.h').read_text().split('static int transferT')[0])
put('driver.h',(prev/'profile.h').read_text().replace('transferS(mode==-1)','couple(mode==-1)').replace(r'printf("\\n")',r'printf("\n")'))
subprocess.run([sys.argv[1],'cc','-O3','-march=native','pair.c','-o','pair.exe'],check=True)
