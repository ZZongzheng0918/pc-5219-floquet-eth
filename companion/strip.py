"""Two independent light-cone contractions, with optional exact integer tests.
No eigensolver, no infinite-size extrapolation. Python 3.10+ and NumPy.
"""
from itertools import product
from functools import lru_cache
import numpy as np
if not __debug__:
    raise RuntimeError('assertions required')

gates=(((3,4,5),(-12,5,13),(-15,8,17)),
       ((5,12,13),(8,-15,17),(-35,12,37)))
def gate_data(d,h):
    u,v,w=gates[h%2]
    return (v,u,w) if d else (u,v,w)
def c(t):
    x,y,z=t
    return (x+1j*y)/z
H=np.array([[1,1],[1,-1]],complex)/(2**.5)
SW=np.eye(4)[[0,2,1,3]]
def gate(d,h):
    u,v,w=map(c,gate_data(d,h))
    return SW@np.kron(H,H)@np.diag([1,v,u,u*v*w])
def kron(seq):
    a=np.ones((1,1),complex)
    for z in seq:
        a=np.kron(a,z)
    return a

def channel(A,G):
    return G@A@G.conj().T
def drop(A):
    n=len(A)//2
    return (A[:n,:n]+A[n:,n:])*.5
def norm(A):
    return np.linalg.norm(A)/np.sqrt(len(A))

@lru_cache(None)
def column(r,d,h):
    # Slots i=0,...,r-1 ordered from the trailing to the leading edge.
    q=[list(map(c,gate_data(d,h+i))) for i in range(r)]
    V=kron(H@np.diag([1,u]) for u,_,_ in q)
    words=[]
    for j in product(range(2),repeat=r):
        W=np.eye(2,dtype=complex)
        for k,(_,v,w) in zip(j,q):
            W=W@H@np.diag([1,v*w**k])
        words.append(W.ravel())
    W=np.array(words)
    gram=W@W.conj().T/2
    return V,gram

def through(A,r,d,h):
    V,M=column(r,d,h%2)
    return channel(M*A,V)

def direct(A,r,d,h,T):
    # Physical brickwork in the moving observation window.
    for t in range(T):
        U=kron([gate(d,h+t)]*r)
        A=drop(channel(np.kron(A,np.eye(2)),U))
    return A

def tilted(A,r,d,h,T):
    assert T>=r-1
    for t in range(r-1):
        U=kron([gate(d,h+t)]*(r-1-t)+[np.eye(2**(1+t))])
        A=drop(channel(A,U))
    for l in range(r-1,T):
        A=through(A,r,d,h+l)
    for s in range(r-1):
        U=kron([np.eye(2**(r-1-s))]+[gate(d,h+T-r+1+s)]*(s+1))
        A=channel(np.kron(A,np.eye(2)),U)
    return A

def verify():
    rng=np.random.default_rng(5219)
    count=0
    for r in range(1,5):
        n=2**(2*r-1)
        for d,h in product(range(2),repeat=2):
            U=gate(d,h)
            assert np.linalg.norm(U.conj().T@U-np.eye(4))<1e-12
            # A completely general non-Hermitian local input, with zero trace.
            A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            A-=np.trace(A)/n*np.eye(n)
            A/=norm(A)
            gam=max(np.max(abs(column(r,d,b)[1]-np.eye(1<<r))) for b in (0,1))
            for T in (r-1,r,r+1,2*r+3):
                F=direct(A,r,d,h,T)
                J=tilted(A,r,d,h,T)
                assert norm(F-J)<1e-11
                assert norm(F)<=gam**((T-r+1)//2)+1e-11
                count+=1
    print('physical and tilted strip, gamma bound PASS',count)
    # Exhaust a basis of the narrow strips.
    count=0
    for r in (1,2):
        n=2**(2*r-1)
        for d,h,T in product(range(2),range(2),[r,r+2]):
            for i in range(n*n):
                A=np.zeros((n,n),complex); A.flat[i]=1
                assert norm(tilted(A,r,d,h,T)-direct(A,r,d,h,T))<1e-12
                count+=1
    print('matrix-unit basis comparisons PASS',count)

if __name__=='__main__':
    verify()
