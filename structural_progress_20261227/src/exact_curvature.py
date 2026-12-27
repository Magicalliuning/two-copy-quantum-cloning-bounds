"""Sharp uniform second-variation coefficient. Standard integer, algebraic and
rational arithmetic. Requires exact reconstruction in curvature_tensor.py."""
from curvature_tensor import load,parts
from exact_pair import pd_point,sign,encl,zero,one,s,k,add,sub,times,mul
from fractions import Fraction as F
from math import gcd,lcm,comb
from functools import reduce
from pathlib import Path
from itertools import product
import numpy as np
import json,sys
if not __debug__:raise RuntimeError('use Python without -O')
def product_s(A):
    a,b,c=np.moveaxis(A,-1,0)
    return np.stack([-2*c,a+17*c,b+2*c],axis=-1)
def hmul(A): # (2k+s) A
    return 34*A+5*product_s(A)-2*product_s(product_s(A))
def reciprocal_pair(A): # multiply quotient by 2^(n-2)
    n=len(A)-1;B=[]
    for i in range(n+1):
        v=(1<<i)*A[i]
        if i>0:v=v+hmul(B[i-1])
        if i>1:v=v-4*B[i-2]
        B.append(v)
    assert not np.any(B[-2]) and not np.any(B[-1])
    return np.stack([b*(1<<(n-2-i)) for i,b in enumerate(B[:-2])])
def quotient(A,sector):
    assert A.shape==(57,29,29,3)
    assert not A[:12].any() and not A[45:].any()
    B=reciprocal_pair(reciprocal_pair(A[12:45]))
    for _ in range([6,4][sector]):
        H=np.cumsum(B,axis=0)
        assert not H[-1].any()
        B=H[:-1]
    assert len(B)==[23,25][sector]
    return B
def bern(A):
    n=len(A)-1;D=lcm(*(comb(n,j) for j in range(n+1)))
    Q=np.array([[comb(i,j)*(D//comb(n,j)) for j in range(n+1)] for i in range(n+1)],object)
    return (Q@A.reshape(n+1,-1)).reshape(A.shape)
def tensor_bern(A,sg):
    H=A.copy()
    if sg<0:H[1::2]*=-1
    return bern(bern(H).swapaxes(0,1)).swapaxes(0,1)
def primitive(P):
    while P and P[-1]==zero:P.pop()
    if not P:return []
    g=gcd(*(t for v in P for t in v))
    return [tuple(int(x//g) for x in y) for y in P]
def poly(A):
    return primitive([tuple(map(int,x)) for x in A])
def sign_at(P,x):
    if not P:return 0
    z=P[-1];d=1
    for t in reversed(P[:-1]):
        d*=x.denominator
        z=add(times(x.numerator,z),times(d,t))
    return sign(z)
def derivative(P):return [times(i,t) for i,t in enumerate(P)][1:]
def normlead(P):
    if not P:return []
    def by(u):return mul(u,s)
    v=P[-1];b=by(v);c=by(b)
    # Rows 1 and 2 of the matrix of multiplication by v.
    a1=(v[1],b[1],c[1]);a2=(v[2],b[2],c[2])
    w=tuple(a1[i-2]*a2[i-1]-a1[i-1]*a2[i-2] for i in range(3))
    h=mul(v,w);assert h[0] and h[1:]==(0,0)
    return primitive([mul(w,t) for t in P])
def polygcd(P,Q):
    P=normlead(P);Q=normlead(Q)
    while Q:
        assert Q[-1][1:]==(0,0)
        while len(P)>=len(Q):
            d=len(P)-len(Q)
            P=primitive([sub(times(Q[-1][0],x),mul(P[-1],y)) for x,y in zip(P,[zero]*d+Q)])
        P,Q=Q,normlead(P)
    return P
def sgn_bound(P,L,U):
    if not P:return 0
    # For c >= 0, interval Horner evaluation on the scale 10^560.
    a=b=0
    for xi in reversed(P):
        l,u=encl(xi)
        A=L if a>=0 else U;B=U if b>=0 else L
        a=l+(a*A.numerator)//A.denominator
        b=u-((-b*B.numerator)//B.denominator)
    assert a<=b
    return 1 if a>0 else (-1 if b<0 else 0)
def scalar_bracket(P):
    a,b=F(1,21),F(1,20)
    assert sign_at(P,a)==1 and sign_at(P,b)==-1
    for _ in range(170):
        mid=(a+b)/2
        t=sign_at(P,mid)
        assert t
        if t>0:a=mid
        else:b=mid
    assert sign_at(P,a)==1 and sign_at(P,b)==-1
    assert sgn_bound(derivative(P),a,b)<0
    return a,b
def inspect(B,pol,L,R,tag):
    zeros=[];algebraic=[];nneg=0
    for i,j in product(range(B.shape[0]),range(B.shape[1])):
        p=poly(B[i,j])
        if not p:
            zeros.append([i,j]);continue
        sg=sgn_bound(p,L,R)
        if sg==1:continue
        if sg==-1:
            if nneg<6:print('negative coefficient',tag,i,j,flush=True)
            nneg+=1;continue
        g=polygcd(pol,p)
        assert len(g)>1 and sign_at(g,L)*sign_at(g,R)<0,(tag,i,j,len(g))
        algebraic.append([i,j,len(g)-1])
    print(tag,'shape',B.shape[:2],'identical',zeros,'algebraic',algebraic,'negative',nneg,flush=True)
    return nneg,zeros,algebraic
def midpoint(A,axis):
    if axis:A=A.swapaxes(0,1)
    n=len(A)-1
    B=[A];C=A
    for i in range(n):
        C=C[:-1]+C[1:];B.append(C)
    L=np.stack([B[i][0]*(1<<(n-i)) for i in range(n+1)])
    R=np.stack([B[i][-1]*(1<<(n-i)) for i in range(n+1)])[::-1]
    return (L.swapaxes(0,1),R.swapaxes(0,1)) if axis else (L,R)
def verify(B,pol,L,R,label,depth=0):
    n,z,w=inspect(B,pol,L,R,label)
    if not n:
        assert len(z)+len(w)<B.shape[0]*B.shape[1]
        # Check every edge that may become an interior point after subdivision.
        for a in [B[0],B[-1],B[:,0],B[:,-1]]:
            assert any(sgn_bound(poly(y),L,R)>0 for y in a)
        for i,j in product([0,-1],repeat=2):
            if depth:assert sgn_bound(poly(B[i,j]),L,R)>0 or (i==-1 and (j==-1 or j==0))
        return [(label,z,w)]
    assert depth<6
    A0,A1=midpoint(B,depth%2)
    return verify(A0,pol,L,R,label+'L',depth+1)+verify(A1,pol,L,R,label+'R',depth+1)
def corner(A):return poly(A.sum(axis=(0,1)))
def out(P,L,R,side,leaves):
    ans=dict(sector=side,root_polynomial=P,interval=[str(L),str(R)],leaves=leaves)
    f=Path('checks/curvature_root.json')
    if f.exists():
        from pair_polynomial import _load_json_strict
        assert _load_json_strict(f)==json.loads(json.dumps(ans))
    else:f.write_text(json.dumps(ans,indent=2)+'\n')
def run():
    T=load()
    Qs=[quotient(a,i) for i,a in enumerate(T)]
    P=[corner(a) for a in Qs]
    for i,p in enumerate(P):
        print('corner Q',i,'degree',len(p)-1,'signs',[(str(x),sign_at(p,x)) for x in [F(1,21),F(49,1000),F(495,10000),F(496,10000),F(1,20)]],flush=True)
    idx=[i for i,p in enumerate(P) if sign_at(p,F(1,20))<0]
    assert idx
    intervals=[scalar_bracket(P[i]) for i in idx]
    L,R=min(intervals);side=idx[intervals.index((L,R))]
    pol=P[side]
    assert F(1,21)<L<R<F(1,20) and R-L<F(1,10**52)
    print('critical sector',side,'lower',L,'upper',R,'floor 10^30',int(L*10**30),int(R*10**30),flush=True)
    AA=parts()
    leaves=[]
    for i,A in enumerate(Qs):
        U=AA[i][0].astype(object)*R.denominator+AA[i][1].astype(object)*R.numerator
        for sg in [1,-1]:
            for t in [F(1,4),F(1,2)]:pd_point(U,sg*t,F(1,2))
            B=tensor_bern(A,sg)
            leaves+=verify(B,pol,L,R,f'{i}/{sg}')
    print('PASS sample PD 8 at rational upper, exact root coefficient signs, corner sign change',flush=True)
    out(pol,L,R,side,leaves)
if __name__=='__main__':run()

