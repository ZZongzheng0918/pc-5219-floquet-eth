"""Recompute strip bounds using only Python integers and fractions.
A denominator is shared by every word of the same length and orientation.
"""
from itertools import product, combinations
from fractions import Fraction as Q
from math import isqrt
if not __debug__:
    raise RuntimeError("assertions required")

G=(((3,4,5),(-12,5,13),(-15,8,17)),
   ((5,12,13),(8,-15,17),(-35,12,37)))
def mul(a,b):
    x,y=a[:2]; u,v=b[:2]
    return x*u-y*v,x*v+y*u
def add(a,b):
    return a[0]+b[0],a[1]+b[1]
def sub(a,b):
    return a[0]-b[0],a[1]-b[1]
def word(j,d,h):
    # Right-multiply the numerator by the integer column factors of H Z(t).
    rows=[((1,0),(0,0)),((0,0),(1,0))]
    sq=1
    for i,k in enumerate(j):
        phases=G[(h+i)%2]
        a,w=phases[1-d],phases[2]
        z=mul(a,w if k else (w[2],0))
        D=a[2]*w[2]
        assert sum(b*b for b in z)==D*D
        rows=[(mul((D,0),add(x,y)),mul(z,sub(x,y))) for x,y in rows]
        sq*=2*D**2
    return tuple(t for row in rows for pair in row for t in pair),sq

def dot2(A,B):
    x=sum(a*b for a,b in zip(A,B))
    y=sum(A[j]*B[j+1]-A[j+1]*B[j] for j in range(0,8,2))
    return x*x+y*y

def gamma2(r):
    result=[]
    for d,h in product(range(2),repeat=2):
        vals=[word(j,d,h) for j in product(range(2),repeat=r)]
        sq=vals[0][1]
        assert all(s==sq and dot2(x,x)==(2*sq)**2 for x,s in vals)
        v=max(dot2(x,y) for (x,_),(y,_) in combinations(vals,2))
        result.append(Q(v,(2*sq)**2))
    assert max(result)<1
    return max(result)
def upper(q,digits=10):
    scale=10**digits
    return (q.numerator*scale+q.denominator-1)//q.denominator

def minL(a,cap):
    t=0; p=Q(1)
    while p>=cap:
        p*=a
        t+=1
    return t
def thresholds():
    tab=[None]+[gamma2(r) for r in range(1,9)]
    for r,g in enumerate(tab[1:],1):
        print(f'r={r} gamma^2 upper in units 1e-10: {upper(g)}')
    assert tab[1]==Q(1,17)
    for k in (1,2):
        w=1; error=Q(0); steps=[]
        for j in range(k):
            r=(w+1)//2
            L=minL(tab[r],Q(1,2*k)-error if j+1==k else Q(1,2*k*k))
            error+=tab[r]**L
            w+=2*(r-1+2*L)
            steps.append((r,L))
        assert 2*k*error<1
        T=w+1
        assert T%2==0
        N=k*(3*T+1)
        N+=N%2
        print('body',k,'steps',steps,'F upper 1e-10',upper(error),'T',T,'sufficient sites',N)
    # For k=3 use the explicit universal height bound in the final round.
    a=tab[1]+tab[3]**minL(tab[3],Q(1,12))
    L=minL(tab[3],Q(1,12))
    assert a<Q(1,6)
    w=5+2*(2+2*L); r=(w+1)//2
    # D_max = (2 * 629^2)^r bounds the squared word denominator.
    # (1-1/B)^B <= 1/2 by the binomial bound. Force 2^-j < residual.
    B=4*(2*629**2)**(2*r)
    j=1
    while Q(1,2**j)>=Q(1,6)-a:
        j+=1
    T=w+2*(r-1+2*j*B)+1
    assert 6*(a+Q(1,2**j))<1 and T%2==0
    N=3*(3*T+1)+1
    print('body 3 final r',r,'L2',L,'sufficient for all even N >= 10^'+str(len(str(N))))
if __name__=='__main__':
    thresholds()
