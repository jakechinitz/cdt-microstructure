from pathlib import Path
a=Path('../Causal sampler audit/u_checked.c').read_text()
assert a.count('#define ROLLBACK_EDGES 256')==1
# A changed patch <= 240 pieces per side has <=2400 edges, even without shared edges.
with open('capacity.c','x') as f:f.write(a.replace('#define ROLLBACK_EDGES 256','#define ROLLBACK_EDGES 2400'))
b=Path('../Corrected universe screen/screen.c').read_text()
with open('base.h','x') as f:f.write(b.split('int main(')[0].replace('../Causal sampler audit/u_checked.c','capacity.c'))
