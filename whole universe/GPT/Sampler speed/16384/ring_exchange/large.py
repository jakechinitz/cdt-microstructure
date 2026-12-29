from test import *
def insert(name,s):
 if name=='longrun_k.h':
  s=s.replace('int main(int argc,char**argv){',(home/'large.h').read_text()+'\nint main(int argc,char**argv){')
  s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);test_ring();return 0;\n char part[300]')
  assert s.count('test_ring();')==1
 return s
if __name__=='__main__':
 for engine in ('whole10','simple10'):
  sub=home/('large'+engine)
  compile_tree(sub,here/engine,insert)
  for t in times[:2]:
   run(sub,t)
   if engine=='simple10':assert (home/str(t)/'largewhole10.csv').read_bytes()==(home/str(t)/'largesimple10.csv').read_bytes()
