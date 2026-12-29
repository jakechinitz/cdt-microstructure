from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
d=Path.cwd()
anchor=d.parents[1]
files={p for p in d.iterdir() if p.is_file() and p.suffix in ('.py','.c','.h','.md','.dat','.times','.csv','.wind','.txt','.geom','.png','.bin')}
for folder,names in {
    'Fragmentation':'segment.py a1_thin.csv a1_spread.csv screen.c scan_kernel.h correct.h angle.dat',
    'Block size screen':'scores.py analyze.py',
    'Simplex without slices':'causal.py',
    'Local time trades':'fixed_guard.h checked_meas.h',
    'Concentration':'read_seed.h',
    'Fixed time geometry':'analysis_fixed.py validate.py clock_section.py launch_fixed.py',
    'Corrected universe screen':'stats.py launch.py',
    'Independent universe tests':'GATES.md'}.items():
    for name in names.split():files.add(d.parent/folder/name)
files.add(anchor/'Free webs 2026-12-26/Whole universe/One or many/seg.py')
for f in files:assert f.is_file(),f
zname='Counting_control.zip'
with ZipFile(zname,'x',compression=ZIP_DEFLATED,compresslevel=4) as z:
    for p in sorted(files):z.write(p,p.relative_to(anchor).as_posix())
with ZipFile(zname) as z:assert z.testzip() is None and len(z.namelist())==len(files)
print(len(files),Path(zname).stat().st_size)
