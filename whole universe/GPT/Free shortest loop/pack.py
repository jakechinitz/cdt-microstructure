from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from loop import src,starts
d=Path.cwd();anchor=d.parents[1]
files={p for p in d.iterdir() if p.is_file() and p.suffix in '.c .py .md .dat .png .csv .bin .geom .wind .events .times .lengths .txt .h'.split()}
for folder,names in {
    'Contact bridge':'angle.dat scan_kernel.h correct.h bridge.c bridge.h audit.h degree.py recover.py launch.py RESULTS.md m0_plain_on.bin m0_plain_on.csv m0_plain_on.events m0_plain_on.geom',
    'Paired faces':'witness0_0.txt witness0_0.wind read.py test.py RESULTS.md',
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
for stem in starts:
    for ext in ['.txt','.wind']:files.add((src/(stem+ext)).resolve())
files.add(anchor/'Free webs 2026-12-26/Whole universe/One or many/seg.py')
for f in files:assert f.is_file(),f
zname='Free_shortest_loop.zip'
with ZipFile(zname,'x',compression=ZIP_DEFLATED,compresslevel=4) as z:
    for p in sorted(files):z.write(p,p.relative_to(anchor).as_posix())
with ZipFile(zname) as z:assert z.testzip() is None and len(z.namelist())==len(files)
print(len(files),Path(zname).stat().st_size)
