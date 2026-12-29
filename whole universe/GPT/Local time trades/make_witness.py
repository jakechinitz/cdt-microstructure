from pathlib import Path
s=Path('k_guard.c').read_text()
s=s.replace('#include "fixed_guard.h"','static void dump(const char*);static int proof;\n#include "fixed_guard.h"')
s=s.replace('if(ok&&FIX)ok=guard();','if(ok&&FIX){ok=guard();if(!ok&&!gmode&&!proof){dump("refused.txt");proof=1;printf("ordinary %d to %d\\n",no,nn_);}}')
a='return ok;}\nstatic void setp('
assert a in s
s=s.replace(a,'if(proof==1){dump("preserved.txt");proof=2;}return ok;}\nstatic void setp(')
with open('capture.c','x') as f:f.write(s)
