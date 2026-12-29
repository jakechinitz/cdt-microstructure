from large import *
def rerun(name):
 for t in times[:2]:
    f=home/str(t);new=f/name
    save(new/'input.state',(f/'input.state').read_bytes())
    save(new/'cases.txt',(f/(name+'.txt')).read_bytes())
    for engine in ['whole10','simple10']:
        run(home/('large'+engine),new)
        print((new/('large'+engine+'.csv')).read_text(),flush=True)
    assert (new/'largewhole10.csv').read_bytes()==(new/'largesimple10.csv').read_bytes()
if __name__=='__main__':rerun('compact')
