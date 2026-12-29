from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from subprocess import check_output
import sys
d=Path.cwd();prior=d.parent/'Local mixing';dest=d/'Rotation_checked.zip'
with ZipFile(dest,'x',compression=ZIP_DEFLATED) as z:
    def add(p):
        z.write(p,p.relative_to(d.parent).as_posix())
    for p in d.iterdir():
        if p.suffix in ['.md','.py','.c','.h','.csv','.moves','.list','.txt','.wind','.png'] or p.name.endswith('_arc.clk'):add(p)
    for dep in ['mix.c','monitor_head.h','probe.c','strict.py','independent.py','verify_clocks.py','curved.py']:add(prior/dep)
    for p in prior.glob('u512_*_16000_*'):
        if p.suffix in ('.wind','.txt','.csv') and 'proof' not in p.name and 'loop' not in p.name and 'exact' not in p.name and 'quadratic' not in p.name:add(p)
    for p in prior.glob('u512_*_32000_0_*'):
        if p.suffix in ('.wind','.txt') and 'exact' not in p.name and 'quadratic' not in p.name:add(p)
    for dep in ['Local time trades/k_guard.c','Local time trades/fixed_guard.h','Local time trades/checked_meas.h','Simplex without slices/causal.py','Corrected universe screen/stats.py','Corrected universe screen/launch.py']:add(d.parent/dep)
    for p in (d.parent/'Fixed time geometry').glob('*.py'):add(p)
with ZipFile(dest) as z:
    assert z.testzip() is None
    files=z.namelist()
    assert len(files)==len(set(files)) and sum(k.endswith('.clk') for k in files)==19
    for i in files:
        if i.endswith('.clk'):
            mode,stem=i.split('/')[1][:-8].split('_',1)
            location='Concentration/' if mode=='turn' else 'Local mixing/'
            for suffix in ('.txt','.wind'):assert location+stem+suffix in files
    print(len(files),dest.stat().st_size)
print(check_output([sys.executable,'-B','verify.py'],text=True))
