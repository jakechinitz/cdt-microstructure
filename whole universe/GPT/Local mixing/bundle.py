from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
here=Path.cwd()
baseline=here.parent/'Fixed time geometry'
target='Local_mixing.zip'
with ZipFile(target,'x',compression=ZIP_DEFLATED) as archive:
    def add(p):archive.write(p,p.relative_to(here.parent).as_posix())
    for p in here.iterdir():
        if p.name.startswith(('thin512_', 'tiny_','small_')) or p.name.endswith('_loop.csv'):continue
        if p.suffix in ('.md','.py','.h','.c','.png','.csv','.npy','.txt','.wind','.moves'):add(p)
    for p in baseline.glob('*.py'):add(p)
    for p in ['monitor.c','PLAN.md','summary_extended.csv','rhat_extended.csv']:add(baseline/p)
    for s in ('thin','warm','spread'):
        for t,n in [(512,6000),(1024,4000),(2048,1200)]:
            prefix=f'u{t}_{s}_{n}_0'
            for suffix in ['txt','wind']:
                add(baseline/f'{prefix}_{n}.{suffix}')
                if t==512:add(baseline/f'{prefix}_0.{suffix}')
            if t==512:add(baseline/f'{prefix}.csv')
    for name in ['Local time trades/k_guard.c','Local time trades/fixed_guard.h','Local time trades/checked_meas.h','Simplex without slices/causal.py','Corrected universe screen/stats.py','Corrected universe screen/launch.py']:add(here.parent/name)
with ZipFile(target) as archive:
    assert archive.testzip() is None
    print(len(archive.namelist()),Path(target).stat().st_size)
