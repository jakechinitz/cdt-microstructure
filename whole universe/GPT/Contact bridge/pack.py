from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
d=Path.cwd()
anchor=d.parents[1]
files={p for p in d.iterdir() if p.is_file() and (p.suffix in ('.py','.md','.dat','.png') or p.name in 'angle.dat scan_kernel.h correct.h bridge.c bridge.h audit.h report.csv intervals.csv points.csv cuts.txt window_results.csv intrinsic.csv'.split() or (p.name.startswith(('s_','m0_','m1_','w0w','w1w','pair','baseline','short.','short_','audit0','audit1','stress')) and p.suffix in ('.times','.csv','.wind','.txt','.geom','.bin','.events')))}
for folder,names in {
    'Paired faces':'paired.c scan_kernel.h correct.h angle.dat gate1.csv gate1.bin gate1.geom witness0_0.txt witness1_0.txt witness0_0.wind witness1_0.wind pinch_0.txt pinch_0.wind read.py test.py RESULTS.md',
    'Capacity incidence':'incidence.py test_rule.py FINDING.md CHANNELS_AND_CLOCK.md',
    'Counting control':'evaluate.py',
    'Fragmentation':'segment.py',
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
zname='Contact_bridge.zip'
with ZipFile(zname,'x',compression=ZIP_DEFLATED,compresslevel=4) as z:
    for p in sorted(files):z.write(p,p.relative_to(anchor).as_posix())
with ZipFile(zname) as z:assert z.testzip() is None and len(z.namelist())==len(files)
print(len(files),Path(zname).stat().st_size)
