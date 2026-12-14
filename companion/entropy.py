"""Numerical checks of (14)-(15) on analytic commuting densities.
These finite tests are supplementary and are not proof by extrapolation.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from itertools import combinations
import numpy as np
from strip import gate,kron
if not __debug__:
    raise RuntimeError("assertions required")

def matrix_function(A,f):
    a,V=np.linalg.eigh(A)
    assert a.min()>0
    return (V*f(a))@V.conj().T
def trace_out(A,i):
    m=1<<i; n=len(A)//(2*m)
    return np.einsum("aibcid->abcd",A.reshape(m,2,n,m,2,n)).reshape(m*n,m*n)
def defect(A,i):
    m=1<<i; n=len(A)//(2*m)
    tr=trace_out(A,i).reshape(m,n,m,n)
    return A-np.einsum("abcd,ij->aibcjd",tr,np.eye(2)/2).reshape(A.shape)
def entropy(A):
    a=np.linalg.eigvalsh(A)
    assert a.min()>0
    return -sum(a*np.log(a))
def energy(A):
    return float(np.vdot(A,A).real/len(A))
def test(n):
    d=1<<n
    G=kron([gate(0,0)]*(n//2))
    W=kron([gate(0,1)]*(n//2))
    p=np.arange(d).reshape((2,)*n).transpose(list(range(1,n))+[0]).ravel()
    U=W[np.ix_(p.argsort(),p.argsort())]@G
    assert energy(U@U.conj().T-np.eye(d))<1e-23
    X=(.31+.17j)*U
    rho=np.eye(d)+X+X.conj().T
    rho/=np.trace(rho)
    assert energy(U@rho-rho@U)<1e-22
    K=-matrix_function(rho,np.log)
    J=K-np.eye(d)*np.trace(K)/d
    a=d*np.linalg.eigvalsh(rho)[0]
    M=max(1,4*np.max(abs(np.linalg.eigvalsh(J))))
    ent=entropy(rho)
    one=[trace_out(rho,i) for i in range(n)]
    S=[entropy(q) for q in one]
    val=[]
    # For (15) take a complete bipartite graph on the two parities.
    nonedges=0.
    for i,j in combinations(range(n),2):
        delta=defect(defect(J,i),j)
        u=S[i]+S[j]-ent-entropy(trace_out(one[j],i))
        inc=entropy(rho+a/(2*M*d)*delta)-ent
        assert u>=inc-1e-10 and inc>=a/(4*M)*energy(delta)-1e-10
        val.append(u)
        if (i-j)%2==0: nonedges+=u
    assert min(val)>1e-6
    # This supplementary stronger comparison is specific to these examples.
    assert nonedges>=a/(4*M)*energy(J)
    print('sites',n,'edges',len(val),'triangle PASS entropy checks PASS')
if __name__=='__main__':
    for n in (4,6,8): test(n)
