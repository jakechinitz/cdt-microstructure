from pathlib import Path
def install(name,b):
 p=Path(name)
 if p.exists():assert p.read_bytes()==b,p
 else:
  with p.open('xb') as f:f.write(b)
