"""Build a standalone observed copy of the exact source under review."""
from pathlib import Path
import hashlib
here=Path(__file__).resolve().parent
src=here.parent/'Native network toy 2026-12-23'/'net3.c'
assert hashlib.sha256(src.read_bytes()).hexdigest()=='f108a7512878c82ee4bdd61ec422c4850ab2fbb7e2137c007b37a6df00174bbc'
head,main=src.read_text().split('int main(int c,char**g){')
assert main.count('report(')==3
out=head+(here/'capture.h').read_text()+'\nint main(int c,char**g){open_capture(c,g);'+main.replace('report(','observed_report(')
with (here/'net3_observed.c').open('x',newline='\n') as f:f.write(out)
