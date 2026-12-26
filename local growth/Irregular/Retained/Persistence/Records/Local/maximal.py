"""Maximum integer degree under the prescribed control and routing schedule.
This is a post-hoc follow-up; leave the stop edge and flatness unchanged."""
import confirm
from confirm import *
if __name__=='__main__':
    preset[0]=83
    dest2=out('longer')
    ideal,actual=filter_choice(31,.25,3)
    print('coefficient residual',abs(ideal-actual).max(),flush=True)
    save(dest2/'coeff.json',dict(ideal=ideal.tolist(),actual=actual.tolist()))
    for arg in sys.argv[1:]:
        mode,r,seed=arg.split(',')
        tag=mode+r+seed
        if mode=='pulse':go(dest2,tag,actual,r,int(seed))
        else:
            pulse.move=use(actual)
            ans=confirm.fixed(45,int(seed),r,settings,[1,-1,0])
            save(dest2/(tag+'.json'),ans)
