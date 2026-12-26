"""First accepted proposal from the regular diamond, under net4.c and net4s.c.
No claim about subsequent lifetime or equilibrium. Ideal uniform proposal draws.
"""
import math
from cage_check import links,rot,inv,flat_raw
def escape(K,sw,allow_turns):
    T=24
    flip=twist=0.
    for w in range(1,T+1):
        q=.30/T+.35/2*(w<=2)+.35/K*(K<=w<2*K)
        if w!=T and (w<K or T-w<K):continue
        flip+=q*(3/4)**3*2**(-6*.388*w-2*(w!=T))
        twist+=q*(2/3)*2**(-4*.388*w-4/3*(w!=T))
    p=(.7*flip+.3*twist) if allow_turns else flip
    return 1/(p*12288), math.exp(sw*12288*math.log1p(-p))
print('K sweeps allow_turns expected_sweeps_to_first_move P(no move by end)')
for K,sw in [(3,140),(5,400),(8,1600),(12,1500)]:
    for turn in (False,True):
        wait,still=escape(K,sw,turn)
        print(K,sw,turn,format(wait,'.7g'),format(still,'.7g'))
for h in (1,3,7):
    v=flat_raw()
    v[2],v[7]=v[7]+h,v[2]+rot.index(inv[h])
    print('A0 p2, A1 p3, h',h,rot[h],'V E chi bad min_chi',links(v,500))
d=1.0731;ch=2.7657
print('Swept area in channel units for one and three ticks',d/ch,3*d/ch)
print('Face area in channels projected and faceted',4*d*d/math.sqrt(3)/ch, math.sqrt(6)*d*d/ch)
for a in (4/math.sqrt(3),math.sqrt(6)):
    print('If face exactly one, d/ch and 1/(d/ch)^2',1/math.sqrt(a*ch),a*ch)
r=2**(-d/ch)
print('Target purity, third moment, implied support rank',r,r*r,1/r)
