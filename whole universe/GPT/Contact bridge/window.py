from diagnose import *
def window():
    g=Path('diagnose_guard.h').read_text().replace('wn!=FIX+1','wn<FIX+1-slack||wn>FIX+1')
    assert 'wn<FIX+1-slack' in g
    put('window_guard.h',g)
    put('window_kernel.h',Path('diagnose_kernel.h').read_text().replace('diagnose_guard','window_guard'))
    put('window.c',Path('diagnose.c').read_text().replace('diagnose_kernel','window_kernel'))
    subprocess.run([sys.argv[1],'cc','-O3','-march=native','window.c','-o','window.exe'],check=True)
    import inspect
    d={}
    exec(inspect.getsource(trial).replace('diagnose.exe','window.exe').replace("f'd{i}", "f'w{i}"),globals(),d)
    with ThreadPoolExecutor(3) as ex:list(ex.map(lambda p:d['trial'](*p),[(0,0),(1,0),(0,1),(1,1)]))
if __name__=='__main__':
    build(sys.argv[1])
    window()
