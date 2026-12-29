from pathlib import Path
p=Path('../../Free webs 2026-12-26/Whole universe/Splitting and held time')
for n in ('k','k2'):
 src=(p/(n+'.c')).read_text()
 def rep(a,b):
  global src
  assert src.count(a)==1,a
  src=src.replace(a,b)
 src=src[:src.index('static int FIX=0')]+src[src.index('static int merge_('):]
 rep('static int hook=0;', '#include "fixed_guard.h"\nstatic int hook=0;')
 rep('ok=touched(A,no+nn_);','ok=touched(A,no+nn_);if(ok&&FIX)ok=guard();')
 rep('if(FIX&&!force&&!merge_ok(x,y)){um++;return 0;}','')
 src=src[:src.index(';if(FIX&&split&&accepted')]+';'+src[src.index('\n',src.index(';if(FIX&&split&&accepted')):]
 for sg in (1,-1):
  src=src.replace('if(!doit(1.))return 0;',f'gmode={sg};gvertex=x;int yes=doit(1.);gmode=0;if(!yes)return 0;',1)
 rep('init();seed(nt,p);','init();if(FIX&&(FIX!=nt||nt<3||nt>=4095))return 92;seed(nt,p);if(FIX&&!has_loop())return 93;')
 rep('dump(v[8]);','printf("ordinary refused short %ld long %ld, cached witness %d\\n",otherShort,otherLong,FIX?wit_ok():0);dump(v[8]);')
 meas='meas.h' if n=='k' else 'meas2.h'
 rep('#include "'+meas+'"','#include "checked_'+meas+'"')
 text=(p/meas).read_text()
 if n=='k':
  text=text.replace('printf("sweep ', 'if(FIX){if(!wit_ok())exit(94);g=FIX;}printf("sweep ')
 with open('checked_'+meas,'x') as f:f.write(text)
 with open(n+'_guard.c','x') as f:f.write(src)
