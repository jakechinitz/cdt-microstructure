from pathlib import Path
import sys,subprocess
prev=Path('../Volume transfer')
def put(name,s):
    p=Path(name)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
for f in ['start.h','length.h','angle.dat','batch.h','exchange.h','spatial.h']:put(f,(prev/f).read_text())
put('native.c',(prev/'transfer.c').read_text().split('#include "transfer.h"')[0]+(prev/'moveP.h').read_text().split('#include "profile.h"')[0]+'\n#include "relocate.h"\n#include "driver.h"\n')
base=Path('../Replica exchange')
if __name__=='__main__':subprocess.run([sys.argv[1],'cc','-O3','-march=native','native.c','-o','native.exe'],check=True)
