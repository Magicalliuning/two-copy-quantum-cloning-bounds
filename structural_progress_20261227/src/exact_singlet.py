"""Pure Python exact check of the one-singlet theorem. No numerical libraries."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import sys,json,copy
if not __debug__: raise RuntimeError('run without -O')
Z=F(0);D=10**11
c=F(1,25);L=F(5195,1000);g=F(953052060034318,10**15)-c/2
def cubic(s):return s**3-2*s**2-17*s+2
def scalar():
    t=F(51970424992900874,10**16)
    assert 5<t<6 and cubic(t)<0 and 4/(t-1)<g+c/2
    assert t>L+F(2,1000)
    for rank,alpha,lam in [(0,F(77,100),F(83,100)),(1,F(63,100),F(915,1000))]:
        for a in [Z,lam]:
            z=alpha-a
            b=(L-2-2*c)/4+(1-alpha)*a-3*g/4
            if rank: sq=z*z+g*g/4;rhs=2*b+z
            else: sq=(z+g/4)**2+3*g*g/16;rhs=b+z+g/4
            assert rhs>0 and rhs**2>sq
            print('scalar rank1',rank,'endpoint',a,'squared slack',rhs**2-sq,flush=True)
def unit(i,n=18):return [int(i==j) for j in range(n)]
def vec(*pairs):
    r=[0]*18
    for i,x in pairs:r[i]+=x
    return r
def add(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def sub(A,B):
    return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]
def mul(k,A):
    return [[k*x for x in row] for row in A]
def outer(a,b):
    return [[F(x*b[j]+a[j]*b[i],2) for j in range(len(a))] for i,x in enumerate(a)]
def quad(a):return outer(a,a)
def tr(A):return list(zip(*A))
def prod(A,B):
    B=tr(B)
    return [[sum(x*y for x,y in zip(a,b) if x and y) for b in B] for a in A]
def restrict(A,U):return prod(prod(U,A),tr(U))
def pd(A):
    """Positive leading minors via fraction-free elimination."""
    n=len(A)
    assert all(len(a)==n for a in A)
    assert all(A[i][j]==A[j][i] for i in range(n) for j in range(n))
    den=lcm(*(x.denominator for a in A for x in a))
    B=[[int(den*x) for x in a] for a in A]
    v=1
    for i in range(n):
        w=B[i][i];assert w>0
        for j in range(i+1,n):
            for k in range(i+1,n):
                y=B[j][k]*w-B[j][i]*B[i][k]
                assert y%v==0
                B[j][k]=y//v
        v=w
    return n
def bases():
    S=[unit(0,9),unit(4,9),unit(8,9)];A=[]
    for i,j in [(1,3),(2,6),(5,7)]:
        S.append([int(k==i or k==j) for k in range(9)])
        A.append([int(k==i)-int(k==j) for k in range(9)])
    B=[row+[0]*9 for row in S]+[[0]*9+row for row in S]
    skew=[row+[0]*9 for row in A]+[[0]*9+row for row in A]
    h=vec((0,1),(4,-1),(8,-1),(9,-1),(13,1),(17,1))
    H=[]
    for u in B[1:]:
        u=u[:];u[0]=-sum(a*b for a,b in zip(h,u))
        assert not sum(a*b for a,b in zip(h,u))
        H.append(u)
    return S,A,H,skew
def interval(I):
    S,A,U,V=bases()
    l,r=I['l'],I['r'];assert type(l)==type(r)==int and 0<=l<r<=85
    alpha=1-F(l,1000);beta=F(r,1000)
    p=vec((0,1),(13,1),(17,1))
    a=vec((13,F(1,2)),(17,F(1,2)),(14,-F(1,2)),(16,-F(1,2)))
    b=vec((4,F(1,2)),(8,F(1,2)),(5,-F(1,2)),(7,-F(1,2)))
    v=vec(*((i,1) for i in (0,4,1,3,9,13,10,12)))
    w=[x+y for x,y in zip(a,b)]
    B=add(mul(L-2-2*c,quad(p)),mul(4,outer(p,w)))
    B=sub(sub(B,mul(4,quad(w))),mul(g,outer(p,v)))
    C0=sub(mul(beta,sub(mul(alpha,outer(p,a)),quad(a))),mul(alpha,outer(a,b)))
    C1=sub(mul(alpha,sub(mul(beta,outer(p,b)),quad(b))),mul(beta,outer(a,b)))
    C2=sub(sub(mul(alpha*beta,quad(p)),mul(beta,outer(p,a))),mul(alpha,outer(p,b)))
    assert len(I['positive'])==3 and len(I['M'])==5
    for k,y in zip(I['positive'],(C0,C1,C2)):
        assert type(k)==int and k>=0
        B=sub(B,mul(F(k,D),y))
    dims=[]
    for M,(i,j,W) in zip(I['M'],[(0,0,S),(0,0,A),(1,1,S),(1,1,A),(0,1,[unit(t,9) for t in range(9)])]):
        assert len(M)==len(W) and all(type(q)==int for row in M for q in row)
        dims.append(pd(M))
        N=restrict(M,tr(W))
        for aa in range(3):
            for bb in range(3):
                for cc in range(3):
                    for dd in range(3):
                        t,u=9*i+3*aa+bb,9*j+3*cc+dd
                        y=F(N[3*aa+cc][3*bb+dd],2*D)
                        B[t][u]-=y;B[u][t]-=y
    dims.extend([pd(restrict(B,U)),pd(restrict(B,V))])
    assert dims==[6,3,6,3,9,11,6]
    return dims
def verify(J,verbose=False):
    assert J['den']==D
    current=0;count=0
    for I in J['intervals']:
        assert I['l']==current
        dims=interval(I)
        count+=len(dims);current=I['r']
        if verbose:print('cover',I['l'],current,'positive definite',dims,flush=True)
    assert current==85
    return count
def check_bad(J,k):
    A=copy.deepcopy(J);I=A['intervals'][0]
    if k==0:I['r']+=1
    if k==1:I['positive'][0]=-1
    if k==2:I['M'][0][0][0]=-1
    if k==3:I['M'][4][2][4]+=1
    if k==4:I['M'][4][0][0]+=100*D
    try:verify(A)
    except AssertionError:return
    raise AssertionError('tamper accepted '+str(k))
def _load_json_strict(path):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    def _no_bool(x):
        if isinstance(x, bool): raise ValueError('unexpected JSON bool')
        if isinstance(x, dict):
            for v in x.values(): _no_bool(v)
        elif isinstance(x, list):
            for v in x: _no_bool(v)
    out=json.loads(Path(path).read_text(encoding='utf-8'),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
    _no_bool(out)
    return out
if __name__=='__main__':
    J=_load_json_strict('checks/singlet.json')
    scalar()
    count=verify(J,True)
    for i in range(5):check_bad(J,i)
    print('PASS f + m0/25 <=',L,'< s - 1/500; PD',count,'tamper rejected 5')

