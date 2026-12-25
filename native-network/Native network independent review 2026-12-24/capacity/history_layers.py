"""Isolate the two kinds of extra edges in the larger model."""
from history_sim import *
if __name__=='__main__':
    par=argparse.ArgumentParser()
    par.add_argument('--output',required=True)
    with open(par.parse_args().output,'x',newline='') as f:
        w=csv.writer(f);w.writerow('add shapes states sample same rearranged up30 up40 down10 unfinished bonds closed_N err'.split())
        for name in ['swaps','joins']:
            H,s,E=make('sewn',True,name)
            p,err=propagation(H,s,E,2048)
            for label,y in [('early',p[:1025]),('late',p[1024:])]:
                a=simpson(y,axis=0)/1024
                assert abs(a-simpson(y[::2],axis=0)/512).max()<1e-5
                w.writerow([name,len(s),len(E),label,*scores(a),err])
                print(name,len(s),len(E),label,np.round(scores(a),6),flush=True)
            f.flush()
