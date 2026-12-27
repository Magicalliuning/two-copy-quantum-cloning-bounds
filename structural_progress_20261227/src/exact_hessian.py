"""Exact transverse Hessian certificate at the padded cubic equality gate.
All field arithmetic uses rational triples in Q[s]. Dense integer polynomial
samples use integer matrices of size <=12 (basis sums have entries <=2).
No eigenvalue tolerance. Run with --objects for arbitrary Python integers.
"""
import numpy as np, sys
from fractions import Fraction as F
from exact_cubic import zero,one,s,k,g4,mul,add,sub,times,by_s,total
from port_certificate import lo,hi
from itertools import combinations,product
DT=object if '--objects' in sys.argv else np.int64
def inv(x):
    a,b,c=x;d,e,f=by_s(x);h,i,j=by_s(by_s(x))
    adj=(e*j-i*f,i*c-b*j,b*f-c*e)
    den=a*adj[0]+d*adj[1]+h*adj[2]
    u=times(F(1)/den,adj)
    assert mul(x,u)==one
    return u
def sign(v):
    if v==zero:return 0
    a,b,c=v
    low=a+b*(lo if b>=0 else hi)+c*(lo*lo if c>=0 else hi*hi)
    high=a+b*(hi if b>=0 else lo)+c*(hi*hi if c>=0 else lo*lo)
    if low>0:return 1
    if high<0:return -1
    raise ArithmeticError('increase isolating precision')
def inertia_psd(H):
    M=[r[:] for r in H];n=len(H);positive=0;null=0
    assert all(M[i][j]==M[j][i] for i in range(n) for j in range(i))
    for i in range(n):
        if M[i][i]==zero:
            assert all(M[i][j]==zero for j in range(i+1,n))
            null+=1;continue
        assert sign(M[i][i])==1,(i,M[i][i])
        positive+=1
        w=inv(M[i][i])
        for j in range(i+1,n):
            if M[i][j]==zero:continue
            q=mul(w,M[i][j])
            for l in range(j,n):
                if M[i][l]!=zero:M[j][l]=sub(M[j][l],mul(q,M[i][l]))
    return positive,null
def inteval(f0,fp,fm):
    assert (fp-fm)%2==0
    return add(times(f0,one),mul(k,add(times((fp-fm)//2,one),times((fp+fm)//2-f0,k))))
def integer(t):return times(int(t),one)
def E(n):return np.eye(n,dtype=DT)
def O(n):return np.zeros((n,n),dtype=DT)
def ip(A,B):return int((A*B).sum())
def basis(n,imag):
    for i in range(n):
        for j in range(i+1-int(imag),n):
            V=O(n);V[i,j]=1
            if i!=j:V[j,i]=1 if imag else -1
            yield V,i,j
def setup(m):
    n=2*m;p=m//2
    assert m in (4,6)
    A=E(n)
    idx=[i*m+j*p+l for i,j,l in product(range(2),repeat=3)]
    perm=[0,5,1,3,4,2,6,7]
    A[:,idx]=E(n)[:,[idx[t] for t in perm]]
    S=E(n).reshape(2,2,p,n).swapaxes(0,1).reshape(n,n)
    R=A.T@S@A
    return A,R
def operators(m,im,external=False):
    n=2*m;p=m//2;A,R=setup(m);t=-1 if im else 1
    act={0,1,p+1};ext={2,5} if external else set()
    def cross(i,j):
        a,b=i%m,j%m
        return (a in act and b in ext) or (b in act and a in ext)
    def M(y):return np.kron(E(2),y)
    ptr=lambda z:z[:m,:m]+z[m:,m:]
    J=lambda z:z.reshape(2,m,2,m).swapaxes(1,3).reshape(n,n)
    L=ptr(A)
    X0=O(m); X0[0,0]=X0[p+1,p+1]=1
    X1=O(m); X1[1,1]=1
    Xs=[X0,X0+X1,X0-X1]
    Ds=[M(X) for X in Xs];Bs=[J(R@D) for D in Ds];Ks=[L@X for X in Xs]
    def q(W,Y):
        # 4 times the t^2 coefficient, and 4 times the linear coefficient.
        # W or iW is skew-Hermitian. Y or iY is symmetric.
        N=M(Y);R1=R@W-W@R;R2=R1@W-W@R1
        T=ptr(A@W);Z=ptr(A@W@W)
        r=[];v=[];r1=[];v1=[]
        for X,D,B,K in zip(Xs,Ds,Bs,Ks):
            H=R1@D+R@N
            H2=R2@D+2*(R1@N)
            Q=T@X+L@Y
            Q2=Z@X+2*(T@Y)
            r.append(ip(H,J(H))+t*ip(B,H2))
            v.append(ip(Q,Q)+t*ip(K,Q2))
            r1.append(ip(B,H));v1.append(ip(K,Q))
        val=sub(times(4,sub(times(ip(Y,Y),s),inteval(*r))),mul(g4,inteval(*v)))
        lin=zero if im else times(2,sub(times(4,sub(mul(s,inteval(*(ip(X,Y) for X in Xs))),inteval(*r1))),mul(g4,inteval(*v1))))
        return val,lin
    b=[];codes=[]
    def addcode(W,Y,kind,i,j):
        if not external or cross(i,j):
            b.append((W,Y));codes.append((kind,i,j))
    for W,i,j in basis(n,im):addcode(W,O(m),0,i,j)
    for Y,i,j in basis(m,True):addcode(O(n),Y,1,i,j)
    def tang(W,Y0=None,Y1=None):
        if Y0 is None:Y0=O(m)
        if Y1 is None:Y1=O(m)
        assert np.all(W.T==(W if im else -W))
        assert np.all(Y0==Y0.T) and np.all(Y1==Y1.T)
        return [integer(W[i,j]) if not h else add(integer(Y0[i,j]),times(int(Y1[i,j]),k)) for h,i,j in codes]
    Tans=[]
    for U,i,j in basis(m,im):
        if not external or cross(i,j):
            Tans.append(tang(M(U),-U@X0-X0@U.T,-U@X1-X1@U.T))
    for U,i,j in basis(p,im):
        if not external or i<2 and j==2:Tans.append(tang(A.T@np.kron(E(4),U)@A))
    if not external:
        for U,i,j in basis(2,im):
            Tans.append(tang(A.T@(np.kron(U,E(m))+M(np.kron(U,E(p))))@A-np.kron(U,E(m))))
        for U,i,j in basis(2,im):
            W=O(n);W[np.ix_([2,m+2],[2,m+2])]=U
            Tans.append(tang(W))
        if not im:Tans.append(tang(O(n),X0,X1))
    return q,b,Tans
def cert(m,im,external):
    q,b,T=operators(m,im,external);n=len(b)
    print('case','external' if external else 'core','imaginary' if im else 'real','variables',n,'tangents',len(T),flush=True)
    diag=[]
    for t in b:
        y,der=q(*t);assert der==zero;diag.append(y)
    # Hessian matrix represents 8 times the quadratic form coefficient.
    H=[[zero]*n for _ in range(n)]
    for i,(U,Y) in enumerate(b):
        H[i][i]=times(2,diag[i])
        for j,(V,Z) in enumerate(b[:i]):
            H[i][j]=H[j][i]=sub(q(U+V,Y+Z)[0],add(diag[i],diag[j]))
    inertia=inertia_psd(H)
    assert all(total(mul(row[i],v[i]) for i in range(n) if v[i]!=zero)==zero for row in H for v in T)
    TG=[[total(mul(a,b) for a,b in zip(t,u) if a!=zero and b!=zero) for t in T] for u in T]
    tangrank=inertia_psd(TG)[0]
    expect=(22,8) if external else ((30,16) if im else (28,10))
    assert inertia==expect and tangrank==inertia[1],(inertia,tangrank)
    print('stationary; exact positive/null',inertia,'tangent rank',tangrank,'H*T=0; full kernel accounted',flush=True)
    return H
if __name__=='__main__':
    assert __debug__
    print('backend:',DT)
    for external in [False,True]:
        for im in [False,True]:
            H=cert(6 if external else 4,im,external)
            if '--tamper' in sys.argv:
                H[0][0]=(-1,0,0)
                try:inertia_psd(H)
                except AssertionError:print('negative-pivot tamper rejected')
                else:raise ArithmeticError
    print('PASS exact cubic-field Hessian')
