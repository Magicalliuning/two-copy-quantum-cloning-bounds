"""Standard-library exact PSD check over Z[s]. No floating point.
Proof by fraction-free positive-pivot symmetric elimination on connected blocks."""
from exact_cubic import zero as O,one as I,add,sub,by_s,times,mul,total,s,k,g4
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd,lcm
if not __debug__:raise RuntimeError('run without -O')
def ip(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    x,y,z=a;r,t,u=b
    return y*u-z*t,z*r-x*u,x*t-y*r
def inverse(a):
    b=by_s(a);c=by_s(b)
    adj=cross(b,c),cross(c,a),cross(a,b)
    det=ip(adj[0],a)
    assert det!=0
    return adj,det
def quotient(c,inv):
    if c==O:return O
    aa,d=inv
    out=[]
    for row in aa:
        q,r=divmod(ip(row,c),d);assert r==0
        out.append(q)
    return tuple(out)
@lru_cache(None)
def bracket(n):
    D=1<<n;a=5*D;b=6*D
    def f(t):return ((t-2*D)*t-17*D**2)*t+2*D**3
    while a+1<b:
        c=(a+b)//2
        if f(c)<0:a=c
        else:b=c
    assert f(a)<0<f(b)
    return D,a,b
def sign(z):
    if z==O:return 0
    a,b,c=z;n=96
    while n<2**18:
        D,l,h=bracket(n)
        lo=a*D**2+b*(l if b>=0 else h)*D+c*(l if c>=0 else h)**2
        hi=a*D**2+b*(h if b>=0 else l)*D+c*(h if c>=0 else l)**2
        if lo>0:return 1
        if hi<0:return -1
        n*=2
    raise ArithmeticError('undecided pivot')
def transpose(M):return [list(t) for t in zip(*M)]
def blocks(M):
    assert M==transpose(M)
    left=set(range(len(M)))
    while left:
        q=[min(left)];left.remove(q[0])
        for j in q:
            r=[i for i in left if M[i][j]!=O]
            left.difference_update(r);q+=r
        yield q
def psd(M,name,verbose=True):
    assert len(M)>0
    stats=[]
    for g in blocks(M):
        A=[[M[i][j] for j in g] for i in g]
        n=len(A);old=I;rank=0
        for j in range(n):
            d=A[j][j]
            if d==O:
                assert all(q==O for q in A[j][j:]),(name,'zero diagonal, nonzero row',g,j)
                continue
            assert sign(d)>0,(name,'negative pivot',g,j)
            rank+=1
            adj=inverse(old)
            for i in range(j+1,n):
                a=A[j][i]
                for m in range(i,n):
                    q=A[i][m];b=A[j][m]
                    if q==O and (a==O or b==O):continue
                    A[i][m]=quotient(sub(mul(d,q),mul(a,b)),adj)
            old=d
        stats.append((n,rank))
    r=sum(b for a,b in stats)
    if verbose:print(name,'order',len(M),'rank',r,'kernel',len(M)-r,'largest block',max(n for n,r in stats),flush=True)
    return r
def kernel(H):
    A=[[Q(y) for y in r] for r in H];n=len(A[0])
    piv=[]
    for k in range(n):
        j=len(piv);l=next((i for i in range(j,len(A)) if A[i][k]),None)
        if l is None:continue
        piv.append(k);A[j],A[l]=A[l],A[j];d=A[j][k]
        A[j]=[q/d for q in A[j]]
        for i in range(len(A)):
            if i!=j and A[i][k]:
                t=A[i][k];A[i]=[a-t*b for a,b in zip(A[i],A[j])]
    out=[]
    for k in range(n):
        if k in piv:continue
        z=[Q(i==k) for i in range(n)]
        for j,i in enumerate(piv):z[i]=-A[j][k]
        d=lcm(*(q.denominator for q in z));v=[int(q*d) for q in z]
        assert v[k]==d>0 and all(ip(h,v)==0 for h in H)
        out.append(v)
    assert len(out)+len(piv)==n
    return out
def cp(M,U):
    Z=[[(j,c) for j,c in enumerate(v) if c] for v in U]
    return [[total(times(a*b,M[i][j]) for i,a in A for j,b in B) for B in Z] for A in Z]
def scale(M,t):return [[times(t,y) for y in r] for r in M]
def plus(A,B,d=1):return [[add(x,times(d,y)) for x,y in zip(a,b)] for a,b in zip(A,B)]
def basis_test():
    assert by_s(k)==times(2,I) and sub(by_s(g4),g4)==times(16,I)
    for a in [I,s,k,g4,(54,-32,15)]:
        for b in [s,k,I,g4,(24,15,-36)]:
            assert quotient(mul(a,b),inverse(a))==b
    assert sign(sub(s,times(5,I)))==1 and sign(sub(s,times(6,I)))==-1
    J=[[I,s,O],[s,by_s(s),O],[O,O,k]]
    assert psd(J,'known rank',False)==2
    for z in [sub(k,I),O]:
        M=[r[:] for r in J]
        M[1][1]=add(M[1][1],z)
        if z==O:M[1][2]=M[2][1]=I
        try:psd(M,'bad',False)
        except AssertionError:pass
        else:raise AssertionError('failed to detect indefinite example')
    print('PASS cubic division, signs, singular PSD and two indefinite controls',flush=True)
if __name__=='__main__':basis_test()

