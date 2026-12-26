"""Finite construction of a first connection with a reference. No external simulator.
Compare an isometric enlargement with a fixed-space realization from a blank.
"""
from math import sqrt
import numpy as np
assert __debug__
# Input spectator register with arbitrary superposition. New two-ended relation
# is a Bell bond, with one scaled two-level residual on each endpoint.
def pair():
    edge=np.array([0,1,1,0],complex)/sqrt(2)
    res=np.diag(np.sqrt([.37,.63])).reshape(-1)
    joint=np.kron(edge,np.kron(res,res)).reshape(4,2,2,2,2)
    # slots: bond, left residual, right residual, left purifier, right purifier
    z=joint.transpose(0,1,3,2,4).reshape(16,4)
    target=np.kron(np.outer(edge,edge),np.diag([.37**2,.37*.63,.37*.63,.63**2]))
    assert np.allclose(z@z.conj().T,target)
    assert np.linalg.matrix_rank(target)==4
    return z.reshape(-1)

def check():
    phi=pair()
    # Output wires: fresh pair with purifiers, then old input transferred to history.
    grow=np.kron(phi[:,None],np.eye(2))
    e0=np.eye(len(phi))[:,0]
    b=e0-phi
    U=np.eye(len(phi))-2*np.outer(b,b.conj())/np.vdot(b,b)
    fixed=np.kron(U,np.eye(2))
    activate=fixed@np.kron(e0[:,None],np.eye(2))
    assert np.allclose(fixed.conj().T@fixed,np.eye(len(fixed)))
    assert np.allclose(grow,activate) and np.allclose(grow.conj().T@grow,np.eye(2))
    print("full operator max error, isometry vs initialized unitary",np.max(abs(grow-activate)))
    # Identical controls and a reference entangled with the prior register.
    idle=np.kron(e0[:,None],np.eye(2))
    ref=np.array([[1,1j],[1j,1]])/2
    out=[]
    for V in [grow,activate]:
        w=np.vstack([.6*idle,.8*V])
        state=(w@ref).reshape(2,64,2,2)
        out.append(state)
        old=np.einsum('gair,gajs->irjs',state,state.conj())
        assert np.allclose(old,np.einsum('ir,js->irjs',ref,ref.conj()))
    print("coherent controlled states with a reference, norm error",np.linalg.norm(out[0]-out[1]))
    # Direct-sum distinguishability bound for a branch-independent reversible input:
    # two independent records require a product of dimensions, not their sum.
    print("minimal purifier rank in this scaled example 4, old code dimension 2, joint minimum",4*2)
if __name__=='__main__':check()
