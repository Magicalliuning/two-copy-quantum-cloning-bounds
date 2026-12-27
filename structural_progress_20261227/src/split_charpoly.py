"""Second verification of projected transmission. Standalone Python, integer only.
Use k=2/s, the reference/first swap, orthogonal projection and coefficients
of det(1+tM). No import from the search, cubic-field, or first PSD checker.
"""
from pathlib import Path
from math import gcd,lcm
from functools import lru_cache
import json,sys
if not __debug__:raise RuntimeError("assertions required")
Z=(0,0,0);U=(1,0,0)
def add(x,y):return x[0]+y[0],x[1]+y[1],x[2]+y[2]
def mul(r,x):return r*x[0],r*x[1],r*x[2]
def sub(x,y):return x[0]-y[0],x[1]-y[1],x[2]-y[2]
def times(x,y):
    a,b,c=x;d,e,f=y
    # k^3=17k^2+4k-4. Reduce k^4 first.
    r=c*f
    h=b*f+c*e+17*r
    return a*d-4*h,a*e+b*d+4*h-4*r,a*f+b*e+c*d+4*r+17*h
def divide(x,d):
    assert d>0 and all(t%d==0 for t in x)
    return tuple(t//d for t in x)
@lru_cache(None)
def root(n):
    w=1<<n;a=3*w//8;b=2*w//5+1
    f=lambda y:y**3-17*y*y*w-4*y*w*w+4*w**3
    assert f(a)>0>f(b)
    while a+1<b:
        t=(a+b)//2
        if f(t)>0:a=t
        else:b=t
    assert f(a)>0>f(b)
    return w,a,b
def positive(x):
    if x==Z:return False
    a,b,c=x
    for n in (160,320,640,1280,2560,5120,10240,20480,40960):
        d,l,u=root(n)
        t=a*d*d
        if t+min(b*l,b*u)*d+min(c*l*l,c*u*u)>0:return True
        if t+max(b*l,b*u)*d+max(c*l*l,c*u*u)<0:return False
    raise ArithmeticError('unresolved sign')
def characteristic(M):
    # Generate elementary symmetric functions and abort on first negative.
    n=len(M);F=[[U if i==j else Z for j in range(n)] for i in range(n)]
    sparse=[[(h,x) for h,x in enumerate(row) if x!=Z] for row in M]
    rank=0
    for k in range(1,n+1):
        T=[[Z]*n for _ in range(n)];tr=Z
        for i,row in enumerate(sparse):
            for j in range(i,n):
                acc=Z
                for h,x in row:
                    if F[h][j]!=Z:acc=add(acc,times(x,F[h][j]))
                T[i][j]=T[j][i]=acc
            tr=add(tr,T[i][i])
        c=divide(tr,k)
        if c!=Z:
            assert positive(c),('negative determinant coefficient',k,n)
            rank=k
        F=[[sub(c if i==j else Z,T[i][j]) for j in range(n)] for i in range(n)]
        if not any(any(t!=Z for t in row) for row in F):return rank
    raise AssertionError('Cayley-Hamilton failed')
def certify(A,tag):
    assert A==[list(v) for v in zip(*A)]
    unseen=set(range(len(A)));r=0;ns=[]
    while unseen:
        ids=[min(unseen)];unseen.remove(ids[0])
        for i in ids:
            nbr=[j for j in unseen if A[i][j]!=Z]
            ids+=nbr;unseen.difference_update(nbr)
        r+=characteristic([[A[i][j] for j in ids] for i in ids])
        ns.append(len(ids))
    print(tag,'order',len(A),'rank',r,'largest independent coordinate block',max(ns),flush=True)
    return r
def tensor(i):return i//4,i//2%2,i%2
def exch(i):
    x,y,z=tensor(i)
    return 4*y+2*x+z
def swap(i):return 8*exch(i//8)+i%8
pairs=[divmod(i,8) for i in range(64)]
diag=[int(a==b) for a,b in pairs]
fl=[8*b+a for a,b in pairs]
bell=[(1 if a==b else 0)-(1 if exch(a)==b else 0) for a,b in pairs]
def raw_constraints():
    tests=((0,1,0,0),(0,0,1,0),(1,0,0,-1))
    rows=[]
    for t in tests:
        for left in [False,True]:
            for right in [False,True]:
                u=[]
                for a,b in pairs:
                    i=exch(a) if left else a;j=exch(b) if right else b
                    u.append(t[2*(i//4)+j//4]*int(i%4==j%4))
                rows.append(u)
    return rows
def dot(v,w):return sum(a*b for a,b in zip(v,w))
def orthogonal(rows):
    # Integer Gram-Schmidt, then a positive multiple of the null projector.
    basis=[]
    for w in rows:
        v=w
        for r in basis:
            m=dot(v,r);d=dot(r,r)
            if m:v=[d*a-m*b for a,b in zip(v,r)]
        g=gcd(*v)
        if g:basis.append([q//g for q in v])
    den=lcm(*(dot(q,q) for q in basis))
    H=[[int(i==j)*den-sum(r[i]*r[j]*(den//dot(r,r)) for r in basis) for j in range(64)] for i in range(64)]
    assert all(dot(t,r)==0 for t in rows for r in H)
    assert all(dot(H[i],H[j])==den*H[i][j] for i in range(64) for j in range(64))
    assert sum(H[i][i] for i in range(64))==den*(64-len(basis))
    return [[(i,v) for i,v in enumerate(row) if v] for row in H],64-len(basis)
def restrict(A,Q):
    def pair(v,w):
        y=Z
        for i,b in v:
            for j,c in w:y=add(y,mul(b*c,A[i][j]))
        return y
    return [[pair(v,w) for w in Q] for v in Q]
def matrix(src,n):
    assert type(src)==list and len(src)==3
    for layer in src:
        assert type(layer)==list and len(layer)==n
        for r in layer:assert type(r)==list and len(r)==n and all(type(q)==int for q in r)
    # Return 2*d times a matrix read in basis 1,s,s^2.
    def convert(a,b,c):return 2*a+4*b+42*c,17*b+32*c,-b-2*c
    T=[[convert(*(L[i][j] for L in src)) for j in range(n)] for i in range(n)]
    assert T==[list(q) for q in zip(*T)]
    return T
def read(fn):
    def unique(p):
        assert len(dict(p))==len(p)
        return dict(p)
    def bad(v):raise ValueError(v)
    z=json.loads(Path(fn).read_text(),object_pairs_hook=unique,parse_float=bad,parse_constant=bad)
    assert set(z)=={'P','Q','L','X','U','den','eta'}
    assert type(z['den'])==int and z['den']>0
    assert type(z['eta'])==list and len(z['eta'])==2 and all(type(n)==int and n>0 for n in z['eta'])
    assert type(z['U'])==list and len(z['U'])==3 and all(type(v)==list and len(v)==2 for v in z['U'])
    return z
def check(fn):
    z=read(fn);D=2*z['den'];e,h=z['eta']
    print('checking',fn,'eta',e,h,flush=True)
    P,Q,L,X=[matrix(z[r],32 if r=='L' else 64) for r in ('P','Q','L','X')]
    for i in range(64):
        for j in range(64):assert add(X[i][j],X[swap(i)][swap(j)])==Z
    ranks=[certify(A,t) for A,t in [(P,'P'),(Q,'Q'),(L,'L')]]
    ell=[]
    for a,b in pairs:
        v=Z
        for j in range(4):v=add(v,L[8*j+a][8*j+b])
        ell.append(v)
    for ix,sg in enumerate((1,-1)):
        V=matrix([layer[ix] for layer in z['U']],64)
        proj,dim=orthogonal(raw_constraints()+([diag] if ix else []))
        assert dim==55-ix
        print('restricted dimension',dim,flush=True)
        for sign in [1,-1]:
            def yz(i,j):
                y=L[i%32][j%32] if i//32==j//32 else Z
                return add(add(y,X[i][j]),mul(sign,V[i][j]))
            H=[[yz(i,j) for j in range(64)] for i in range(64)]
            ranks.append(certify(restrict(H,proj),'Y+U' if sign==1 else 'Y-U'))
        def row(i):
            a,b=pairs[i]
            j,x,y=tensor(a);k,u,v=tensor(b)
            return (j,k) if x==v and y==u else None
        def raw(i,j):
            a,b=pairs[i];c,d=pairs[j]
            # Scale the unsymmetrized residual by 32*h*D.
            r=int(row(i) is not None and row(j)==row(i)[::-1])
            m=mul(4*h*D*diag[i]*diag[j],(4,17,-1))
            m=sub(m,mul(D*(diag[i]*bell[j]+bell[i]*diag[j]),(2*h+4*e,15*h,-h)))
            m=add(m,(sg*D*(4*e*bell[i]*bell[j]-32*h*r),0,0))
            m=sub(m,mul(8*h,add(mul(diag[i],ell[j]),mul(diag[j],ell[i]))))
            A=add(P[8*a+c][8*b+d],mul(sg,Q[8*a+c][8*b+d]))
            return add(m,mul(32*h,sub(V[i][fl[j]],A)))
        H=[[raw(i,j) for j in range(64)] for i in range(64)]
        def sym(i,j):return add(H[i][j],H[j][i])
        A=[[add(sym(i,j),sym(fl[i],fl[j])) for j in range(64)] for i in range(64)]
        ranks.append(certify(restrict(A,proj),'K'))
    print('PASS independent characteristic coefficients',fn,ranks,flush=True)
def tests():
    a=(0,1,0);s2=(4,17,-1)
    assert times(a,s2)==(4,0,0)
    assert times(sub(s2,(2,0,0)),(2,15,-1))==(64,0,0)
    assert positive(a) and positive(sub(U,a))
    assert characteristic([[U,a],[a,times(a,a)]])==1
    for M in [[[U,a],[a,Z]],[[U,Z],[Z,sub(a,U)]],[[Z,a],[a,Z]]]:
        try:characteristic(M)
        except AssertionError:continue
        raise AssertionError('indefinite control')
    print('PASS alternate cubic basis, singular control, three indefinite controls',flush=True)
if __name__=='__main__':
    tests()
    for path in sys.argv[1:]:check(path)
