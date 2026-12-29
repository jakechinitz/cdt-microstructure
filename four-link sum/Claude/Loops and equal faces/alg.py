# (A) check by force: all closed loops => steps commute. random side-steps on small sets, names 0..3, connected; keep those with all hexagons closed
import itertools
n_ok=0;bad=0
for n in (2,3,4):
    P=list(itertools.permutations(range(n)))
    for a in itertools.product(P,repeat=3):
        A=[tuple(range(n))]+list(a) # out_0 = identity by naming the other side
        inv=[tuple(sorted(range(n),key=lambda i:p[i])) for p in A]
        ok=all(A[j][inv[k][A[i][x]]]==A[i][inv[k][A[j][x]]] for i,j,k in itertools.permutations(range(4),3) for x in range(n))
        com=all(A[i][A[j][x]]==A[j][A[i][x]] for i in range(4) for j in range(4) for x in range(n))
        if ok:n_ok+=1;bad+=not com
print('webs with every loop closed',n_ok,'of these not flat',bad)
