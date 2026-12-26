"""Price and conditional relative-strength diagnostic from the matched same-tick pair."""
import math,csv,argparse
p=argparse.ArgumentParser()
p.add_argument('--kappa',type=float,default=.0459)
p.add_argument('--price',type=float,default=0.)
p.add_argument('--extra-factor',type=float,default=1.)
p.add_argument('--target',type=float,default=0.)
args=p.parse_args()
if abs(args.target)>=1 or args.extra_factor<=0:p.error("require -1 < target < 1 and positive factor")
with open('contrasts.csv') as f:
    rows=[r for r in csv.DictReader(f) if r['test'] in ('adjacent','continued')]
assert len(rows)==3
z=[args.kappa*float(r['dC'])-args.price*float(r['dV']) for r in rows]
assert max(z)-min(z)<1e-8
logr=z[0]+math.log(args.extra_factor)
print('If these Euclidean weights were used as strengths')
print('gap/tip',math.exp(logr),'effective d',math.tanh(.5*logr))
print('remaining multiplier to reach target',math.exp(2*math.atanh(args.target)-logr))
print('neutral four-volume price without an extra factor',args.kappa*float(rows[0]['dC'])/float(rows[0]['dV']))
