"""Independent circuit checks for the sparse Pauli compression.
Small rings use the full matrix. The larger check uses directed light cones.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
import pair, strip
from itertools import product, combinations
P=pair.P
if not __debug__:
    raise RuntimeError("assertions required")

def kron(seq):
    A=np.ones((1,1),dtype=np.int64)
    for x in seq:
        A=np.kron(A,x)%P
    return A
def full(n):
    # Binary input indices are big-endian. Build both layers by their entries.
    m=1<<n
    indices=np.arange(m)
    ix=(indices[:,None]>>np.arange(n-1,-1,-1))&1
    def layer(h,sign):
        G=pair.gate(h,sign)
        result=np.ones((m,m),dtype=np.int64)
        for i in range(h,n,2):
            j=2*ix[:,i]+ix[:,(i+1)%n]
            result=result*G[j[:,None],j[None,:]]%P
        return result
    U=layer(1,1)@layer(0,1)%P
    V=layer(0,-1).T@layer(1,-1).T%P
    assert np.array_equal(U@V%P,np.eye(m,dtype=np.int64))
    basis=list(pair.labels(n,2))
    M=np.array([kron(pair.paulis[i] for i in v) for v in basis])
    J=U@M%P@V%P
    direct=M.transpose(0,2,1).reshape(len(M),-1)@J.reshape(len(M),-1).T%P*pow(m,-1,P)%P
    A=np.zeros_like(direct)
    idx={}
    for i,v in enumerate(basis):
        for y,b in pair.image(v,1):
            idx.setdefault(y,[]).append((i,b))
    for j,v in enumerate(basis):
        for y,b in pair.image(v,0):
            for i,a in idx.get(y,()):
                A[i,j]+=a*b
    assert np.array_equal(A%P,direct)
    print('full-ring Pauli projection',n,'sites',direct.size,'entries PASS')

def geometry():
    c=0
    for n in range(14,66,2):
        for x,y in combinations(range(n),2):
            if (y-x)>n//2:
                x,y=y,x
            length=(y-x)%n
            if length<3:
                continue
            # Even separation moves in parallel. Odd separation uses outward motion.
            dx=-1
            dy=1 if length%2 else -1
            A={(x+dx*k)%n for k in (-1,0,1,2)}
            B={(y+dy*k)%n for k in (-1,0,1,2)}
            assert len(A|B)==8
            size=(y+2*dy-x-2*dx)%n
            assert 3<=size<=n-3
            c+=1
    print('pair geometry N=14..64',c,'PASS')

def backwards():
    hh=np.kron(strip.H,strip.H)
    for h in range(2):
        assert np.allclose(hh@strip.gate(0,h).conj().T@hh,strip.gate(1,h).conj(),atol=1e-13,rtol=0)
    print('inverse rotation and reflection PASS')

if __name__=='__main__':
    for n in [2,4,6]:
        full(n)
    geometry()
    backwards()
