from pathlib import Path
import sys,subprocess
p=Path('../Vertex relocation')
def put(name,text):
    f=Path(name)
    if not f.exists():f.write_text(text)
    assert f.read_text()==text
for name in ('start.h','length.h','angle.dat','batch.h','exchange.h','spatial.h','relocate.h'):
    put(name,(p/name).read_text())
put('longer.c',(p/'native.c').read_text().replace('#include "driver.h"','#include "longer.h"'))
subprocess.run([sys.argv[1],'cc','-O3','-march=native','longer.c','-o','longer.exe'],check=True)
