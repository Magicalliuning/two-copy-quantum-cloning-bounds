"""Exact, standalone verification of dimension-independent Hilbert-Schmidt estimates.
Only standard-library integers and Fractions. No solver or irreducible-spin
reduction is used. All tests are in the unaveraged physical coordinates.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import lcm
import json
if not __debug__: raise RuntimeError('run without -O')
def eye(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def tr(A):return list(map(list,zip(*A)))
def dot(u,v):return sum(a*b for a,b in zip(u,v) if a and b)
def mm(A,B):
    Bt=tr(B)
    return [[dot(r,c) for c in Bt] for r in A]
def plus(A,B,f=1):return [[x+f*y for x,y in zip(r,s)] for r,s in zip(A,B)]
def add(u,v,f=1):return [x+f*y for x,y in zip(u,v)]
def ip(A,B):return sum(dot(r,s) for r,s in zip(A,B))
def pin(B,A):return mm(mm(B,A),tr(B))
def reshape(M,n):
    return [[M[(i//n)*n+j//n][(i%n)*n+j%n] for j in range(n*n)] for i in range(n*n)]
def pd(M,name,quiet=False):
    """Fraction-free positive leading-principal-minor test, no rounding."""
    assert tr(M)==M
    n=len(M);den=lcm(*(getattr(x,'denominator',1) for row in M for x in row))
    A=[[int(x*den) for x in row] for row in M]
    prev=1;low=None
    for i in range(n):
        d=A[i][i]
        assert d>0,(name,i,d)
        ratio=F(d,den*prev)
        if low is None or ratio<low:low=ratio
        for j in range(i+1,n):
            for k in range(j,n):
                A[j][k],r=divmod(d*A[j][k]-A[i][j]*A[i][k],prev)
                assert r==0
        prev=d
    if not quiet:
        print(name,'order',n,'positive pivots',n,'floor(1e14*min pivot)',(10**14*low).__floor__(),flush=True)
def upper_gamma():
    lo=F(5197042499290087486234,10**21)
    assert 5<lo<6 and lo**3-2*lo**2-17*lo+2<0
    g=F(953052060034318,10**15)
    assert g*(lo-1)>4
    return g
g=upper_gamma();eps=F(1,10**10)
LAMBDA=F(52375395,10**7);MU=F(259940529,10**8)
def negtest(fun):
    try:fun()
    except AssertionError:print('tamper rejected')
    else:raise ArithmeticError
def data(name):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    z=json.loads(Path('checks/'+name+'_dual.json').read_text(encoding='utf-8'),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
    assert z['unit']==10**12
    return z
def verify_matrix(A,n):
    assert len(A)==n and all(len(row)==n for row in A)
    assert all(type(t)==int for row in A for t in row)
    assert A==tr(A)
def sparse_basis(rows):
    """Integer basis for the common kernel of disjoint +/-1 rows."""
    piv=[next(i for i,v in enumerate(r) if v) for r in rows]
    basis=[]
    for j in range(64):
        if j in piv:continue
        v=[0]*64;v[j]=1
        for i,r in zip(piv,rows):v[i]=-r[j]*r[i]
        assert all(dot(v,r)==0 for r in rows)
        basis.append(v)
    return basis
def general(label='physical',af=F(1),cv=F(0),cm=F(0),lam=LAMBDA,err=eps,r_sign=1):
    assert r_sign in (-1,1) and (label=='minus' or r_sign==1)
    data0=data(label);unit=data0['unit']
    P,Q=data0['PH'],data0['PQ']
    for M,name in [(P,'physical PH'),(Q,'physical PQ')]:
        verify_matrix(M,64);pd(M,name+' unscaled')
    RH=reshape(P,8);RQ=reshape(Q,8)
    p=[0]*64;b=[0]*64
    L=[[[0]*64 for j in range(2)] for i in range(2)]
    S=[[[0]*64 for j in range(2)] for i in range(2)]
    for i,j in product(range(2),repeat=2):
        for u in range(4):
            L[i][j][8*(4*i+u)+4*j+u]=1
            S[i][j][8*(4*i+u)+4*j+2*(u%2)+u//2]=1
        for bit in range(2):
            b[8*(4*i+2*(1-i)+bit)+4*j+2*(1-j)+bit]=(-1)**(i+j)
    p=[F(t,2) for t in add(L[0][0],L[1][1])]
    flip=[(i%8)*8+i//8 for i in range(64)]
    def slack(sign,Lam):
        def entry(a,b1):
            h=(p[a]*b[b1]+p[b1]*b[a])*(af*g+(cv+2*cm)/4)/2
            r=r_sign*af*sum(S[i][j][a]*S[j][i][b1] for i,j in product(range(2),repeat=2))-cm*b[a]*b[b1]/8
            return Lam*p[a]*p[b1]-h-sign*r-F(RH[a][b1]+sign*RQ[a][b1],unit)+err*(a==b1)
        A=[[entry(i,j) for j in range(64)] for i in range(64)]
        # H and Q are real symmetric and invariant under simultaneous index reversal.
        # Integer rounding of the external multipliers need not preserve the latter.
        K=[[(A[i][j]+A[j][i]+A[flip[i]][flip[j]]+A[flip[j]][flip[i]])/4 for j in range(64)] for i in range(64)]
        Z=sparse_basis([L[0][1],L[1][0]]+([add(L[0][0],L[1][1],-1)] if sign==1 else [L[0][0],L[1][1]]))
        assert len(Z)==(61 if sign==1 else 60)
        return pin(Z,K)
    for sign in (1,-1):pd(slack(sign,lam),'physical slack '+str(sign))
    if label!='physical':
        assert af>0
        return lam+32*err
    negtest(lambda:pd(slack(1,F(52,10)),'lowered target',True))
    bad=[r[:] for r in Q];bad[0][0]=-1
    negtest(lambda:pd(bad,'changed multiplier',True))
    U=lam+32*err
    assert U<F(523753951,10**8)
    print('arbitrary unsigned f <=',U,'< 5.23753951')
def control():
    z=data('control');unit=z['unit'];Q=z['Q']
    assert len(Q)==4
    for n,(a,b1) in enumerate(zip(Q,[6,3,6,3])):
        verify_matrix(a,b1);pd(a,'controlled multiplier '+str(n)+' unscaled')
    E=eye(9);D,P,N=E[0],E[4],E[8];T,J=add(E[1],E[3]),add(E[5],E[7])
    B=[D,P,N,T,add(E[2],E[6]),J];C=[add(D,P),add(D,N)]+B[3:]
    Z=[add(E[i],E[j],-1) for i,j in ((1,3),(2,6),(5,7))]
    rows=(B,Z,C,Z)
    t=add(add(D,P),N);v=add(add(D,P),T)
    def lift(a,b1):return plus(pin(tr(B),a),pin(tr(Z),b1))
    d0=reshape(lift(Q[0],Q[1]),3);d1=reshape(lift(Q[2],Q[3]),3)
    def slack(h,mu):
        sign=1 if h<2 else -1
        u=add(D,J,sign)
        def entry(i,j):
            f=mu*t[i]*t[j]-g*(t[i]*v[j]+t[j]*v[i])/2
            return (f if sign==1 else 0)-u[i]*u[j]-F(d0[i][j]+sign*d1[i][j],unit)
        M=[[entry(i,j) for j in range(9)] for i in range(9)]
        return plus(pin(rows[h],M),eye(len(rows[h])),eps)
    for h in range(4):pd(slack(h,MU),'controlled slack '+str(h))
    negtest(lambda:pd(slack(0,F(259,100)),'control lowered target',True))
    bad=[r[:] for r in Q[1]];bad[0][0]=-1
    negtest(lambda:pd(bad,'control changed multiplier',True))
    U=2*MU+12*eps
    assert U<F(519881059,10**8)
    print('control f <=',U,'< 5.19881059')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    print('strict upper approximation to gamma',g,'eps',eps)
    general();control();print('PASS: full unaveraged physical duals and four tamper tests')
