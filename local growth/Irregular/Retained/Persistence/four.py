from filtering import *
def four(g,z,prep,m,ridge=4.):
    g,z=original(g,z,prep,m,ridge)
    return g,correct(g,z,(2/3,)*4)
def control(g,z,prep,m,ridge=4.):
    return g,correct(g,z,(2/3,)*4)
if __name__=='__main__':
    o=out('four')
    pulse.steps[0]=92
    for spec in sys.argv[1:]:
        tag,r,seed,sig=spec.split(',')
        pulse.move=control if tag=='stationary' else four
        run(o,45,r,int(seed),float(sig),name=tag)
