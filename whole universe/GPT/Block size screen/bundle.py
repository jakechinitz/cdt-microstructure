from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import csv
d=Path.cwd()
zpath=d/'Block_size_screen.zip'
with ZipFile(zpath,'x',compression=ZIP_DEFLATED) as z:
    def add(p):
        z.write(p,p.relative_to(d.parent).as_posix())
    for p in d.iterdir():
        if p.suffix in ('.py','.c','.h','.txt','.md','.png','.wind','.csv','.times','.geom','.dat'):add(p)
    for dep in ['Local mixing/mix.c','Local mixing/monitor_head.h','Concentration/read_seed.h','Concentration/diagnose.py','Local time trades/k_guard.c','Local time trades/checked_meas.h','Local time trades/fixed_guard.h','Simplex without slices/types4.py','Simplex without slices/causal.py','Simplex without slices/HANDOFF.md','Corrected universe screen/stats.py','Corrected universe screen/launch.py','Independent universe tests/GATES.md']:
        add(d.parent/dep)
    for f in ['analysis_fixed.py','clock_section.py','validate.py','launch_fixed.py']:add(d.parent/'Fixed time geometry'/f)
    for s,k in [('thin',0),('spread',1)]:
        for ext in ('txt','wind'):add(d.parent/'Local mixing'/f'u512_{s}_16000_{k}_16000.{ext}')
with ZipFile(zpath) as z:
    assert z.testzip() is None
    names=z.namelist()
    assert len(names)==len(set(names))
    for fn in ('checked_full','checked_quick','legality','carried_checks','buffer_checks'):
        for r in csv.DictReader(open(fn+'.csv')):
            assert all((d.name+'/'+r['stem']+ext) in names for ext in ['.wind','.txt'])
    print(len(names),zpath.stat().st_size)
