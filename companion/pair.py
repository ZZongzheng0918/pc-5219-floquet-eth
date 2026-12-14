"""Exact small-ring tests for the absence of one- and two-body charges.
Compare layer 0 conjugation with inverse layer 1 conjugation in the Pauli basis.
The scalar is omitted. All modular arithmetic represents Gaussian rationals.
"""
from itertools import product, combinations
import numpy as np
if not __debug__:
    raise RuntimeError("assertions required")

P=1009
I=469
assert (I*I+1)%P==0 and all(P%k for k in range(2,32))
def q(x,y,d):
    return (x+y*I)*pow(d,-1,P)%P
DATA=(((3,4,5),(-12,5,13),(-15,8,17)),((5,12,13),(8,-15,17),(-35,12,37)))
def gate(h,sign):
    u,v,w=(q(x,y*sign,d) for x,y,d in DATA[h])
    z=[1,v,u,u*v*w%P]
    return np.array([[z[j]*pow(2,-1,P)*(-1)**((i//2)*(j%2)+(i%2)*(j//2))%P
                      for j in range(4)] for i in range(4)],dtype=np.int64)
paulis=[np.eye(2,dtype=np.int64)]+[np.array(t,dtype=np.int64) for t in
                ([[0,1],[1,0]],[[0,-I],[I,0]],[[1,0],[0,-1]])]
B=np.array([np.kron(x,y)%P for x,y in product(paulis,repeat=2)])
def transition(h):
    g=gate(h,1)
    a=gate(h,-1).T
    assert np.array_equal(g@a%P,np.eye(4,dtype=np.int64))
    if h: g,a=a,g
    # Dot products are bilinear trace pairings. Pauli Y is already in B.
    images=(g@B%P)@a%P
    m=B.transpose(0,2,1).reshape(16,16) @ images.reshape(16,16).T%P
    m=m*pow(4,-1,P)%P
    assert np.array_equal(m.T@m%P,np.eye(16,dtype=np.int64))
    assert np.array_equal((m.T@B.reshape(16,16)%P).reshape(B.shape),images)
    return [[(j//4,j%4,int(m[j,i])) for j in range(16) if m[j,i]] for i in range(16)]
tab=[transition(h) for h in (0,1)]

def labels(n,k):
    for size in range(1,k+1):
        for support in combinations(range(n),size):
            for letters in product((1,2,3),repeat=size):
                a=[0]*n
                for j,b in zip(support,letters):
                    a[j]=b
                yield tuple(a)

def image(v,h):
    n=len(v)
    pairs=[(i,(i+1)%n) for i in range(h,n,2) if v[i] or v[(i+1)%n]]
    terms=[tab[h][4*v[i]+v[j]] for i,j in pairs]
    for z in product(*terms):
        u=[0]*n
        m=1
        for (i,j),(a,b,y) in zip(pairs,z):
            u[i]=a; u[j]=b; m=m*y%P
        yield tuple(u),m

def rank(M):
    A=M.copy()
    r=0
    for j in range(A.shape[1]):
        loc=np.flatnonzero(A[r:,j])
        if len(loc):
            p=r+loc[0]
            A[[r,p]]=A[[p,r]]
            A[r,j:]=A[r,j:]*pow(int(A[r,j]),-1,P)%P
            a=np.flatnonzero(A[r+1:,j])+r+1
            A[a,j:]=(A[a,j:]-A[a,j,None]*A[r,j:])%P
            r+=1
    return r

def test(n):
    basis=list(labels(n,2))
    size=len(basis)
    # Project the layer equality onto images through inverse layer one.
    # The resulting coefficient matrix must have an invariant vector
    # for every non-scalar charge of weight <= 2.
    idx={}
    for j,x in enumerate(basis):
        for y,b in image(x,1):
            idx.setdefault(y,[]).append((j,b))
    A=np.eye(size,dtype=np.int64)
    for j,x in enumerate(basis):
        for y,a in image(x,0):
            for k,b in idx.get(y,()):
                A[k,j]-=a*b
    assert 15**2*P**2<2**63
    r=rank(A%P)
    print('sites',n,'columns',size,'rank',r,'nullity',size-r,flush=True)
    if n>=4:
        assert r==size
    else:
        assert r<size
if __name__=='__main__':
    for n in range(2,13,2):
        test(n)
