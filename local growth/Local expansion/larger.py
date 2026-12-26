from screen import *
if __name__=='__main__':
    o=dest('larger')
    ref=np.load(folder/'screen_20261226_140202_342544/wave.npz')['ref']
    for name,style in [('same','fixed'),('n29','live')]:
        d=solve(29,1283,3,3,ref=ref,style=style,trace=True)
        write(o/(name+'.json'),d);print(name,assess(d),flush=True)
