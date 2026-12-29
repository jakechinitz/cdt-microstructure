from compare import *
s=t=x=y=0
for k in (10,20):
 for n in ('even','hump'):
  name=n+'4096x'+str(k)
  a=past('live',name,100)
  b=past('fast'+str(k),name,100)
  verify_files(a,b)
  s+=a['cpu'];t+=b['cpu'];x+=a['wall'];y+=b['wall']
  print(name,'CPU %.3f -> %.3f, %.3fx. Wall %.2f -> %.2f, %.3fx'%(a['cpu'],b['cpu'],a['cpu']/b['cpu'],a['wall'],b['wall'],a['wall']/b['wall']))
print('Total CPU %.3f -> %.3f %.3fx, wall %.2f -> %.2f %.3fx'%(s,t,s/t,x,y,x/y))
for f in sorted(Path('checks').glob('*/verified.json')):
 z=json.loads(f.read_text())
 key=f.parent.name.split('_')[0]
 p=root/json.loads((root/'verified/hump2048_0200000.json').read_text())['state'] if key=='hump2048x10' else root/'Twenty/pilot/hump4096_200.state'
 b=dict(z,key=key)
 verify_files(dict(b,stem=str(p)[:-6]),b)
 print('Archived replay verified',key,z['length'],'frames bytes',Path(b['stem']+'_%07d.bin'%b['start']).stat().st_size)
