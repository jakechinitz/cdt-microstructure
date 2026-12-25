"""Direct full-turn check on the initial web and counterexamples on held-out inputs."""
from live_geometry import *
from same_switch import moves
from geometry import splice,pocket
def main():
    s=M[en];allmoves=Counter();passed=[]
    for a,b,Z,h in moves(s):
        st=classify(webD(Z));allmoves[st]+=1
        if st=='sphere':passed.append(Z)
    print('direct unrestricted 20 switches',allmoves)
    assert len(passed)==12 and all(any(Z==V for t,m,V in proposals(s)) for Z in passed)
    print('one opening: correct reclosure vs all alternate single twists')
    one=Counter()
    for k,(b,g) in s.items():
        for j,R in enumerate(rot):
            if R[k[1]]==rot[g][k[1]]:
                t=dict(s);t[k]=(b,j);one[j==g,classify(web(t))]+=1
    print(one)
    stats=Counter()
    for i in range(40):
        opts=[z for correct,z in splice(web(s),i,0) if correct]
        assert len(opts)==3
        for z in opts:stats[classify(z)]+=1
    print('40 growth closures x 3 equivalent frame turns',stats)
    assert stats==Counter(sphere=120)
    results=Counter();example=None
    for c,sw,add,back in getdata():
        s=B[c];X=frames(adj(s))
        for m,y,j in sw:
            a,p,b,q=m[:4]
            if (X[a][4],X[a][p])==(X[b][4],X[b][q]):continue
            Z=switched(s,m)
            results[y in B,bool(frames(Z)),classify(webD(Z))]+=1
            if example is None:
                example=dict(source=ix[c],switch=m,role1=(X[a][4],X[a][p]),role2=(X[b][4],X[b][q]),cells=len(s)//2,
                             before=[[a,p,b,*g] for (a,p),(b,g) in adj(s).items() if a<15],
                             after=[[a,p,b,*g] for (a,p),(b,g) in Z.items() if a<15])
                print('Counterexample',ix[c],m,'roles',example['role1'],example['role2'])
    print('exceptional saved moves, destination inside 154, frame-consistent, geometry',results)
    fn=Path('live_counterexample.json');out=json.dumps(example)
    if fn.exists():assert fn.read_text()==out
    else:fn.open('x').write(out)
if __name__=='__main__':main()
