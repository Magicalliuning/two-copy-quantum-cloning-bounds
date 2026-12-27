"""Continuous four-cone control estimate at the exact cubic root.
Standard library, integers and fractions only. Bounds for log and pi are derived
here. No numerical library, imported solver model, phase samples or eigenvalues.
"""
from fractions import Fraction as R
from pathlib import Path
from math import comb,factorial,lcm
from itertools import product
import sys,json
from exact_cubic import zero as O,one as I,add,sub,by_s,times,mul,total,s,k,g4
from exact_physical_dual import pd
g=times(R(1,4),g4)
a=times(R(1,2),s)
def rat(n):return times(R(n),I)
def rootbracket():
    den=10**96;l,r=5*den,6*den
    def f(v):return ((v-2*den)*v-17*den*den)*v+2*den**3
    while r-l>1:
        c=(r+l)//2
        if f(c)<0:l=c
        else:r=c
    assert f(l)<0<f(r) and 5*den<l<r<6*den
    return R(l,den),R(r,den)
lo,hi=rootbracket()
UNIT=10**42
def box(x):
    v,u,w=x
    l=v+u*(lo if u>=0 else hi)+w*(lo*lo if w>=0 else hi*hi)
    r=v+u*(hi if u>=0 else lo)+w*(hi*hi if w>=0 else lo*lo)
    return (int((l*UNIT).__floor__()),-int((-r*UNIT).__floor__()))
def ia(x,y):return x[0]+y[0],x[1]+y[1]
def im(x,y):
    q=[i*j for i in x for j in y]
    return min(q)//UNIT,-((-max(q))//UNIT)
def ir(x,n):
    a,b=n*x[0],n*x[1]
    return min(a,b),max(a,b)
def di(x,d):
    assert d>0
    return x[0]//d,-((-x[1])//d)
def arct(x,alternating,N):
    assert 0<x[0]<=x[1]<=UNIT//2 and 2**(2*N+1)>4*UNIT
    t=x;z=(0,0);y=im(x,x)
    for j in range(N):
        z=ia(z,ir(di(t,2*j+1),-1 if alternating and j%2 else 1))
        t=im(t,y)
    return ia(z,(-1,1))
def constants():
    # log(s/2) = 2 atanh((s-2)/(s+2)); pi/2 by Machin's formula.
    u=(box(times((lo-2)/(lo+2),I))[0],box(times((hi-2)/(hi+2),I))[1])
    q=ir(arct(u,False,80),2)
    p=ia(ir(arct(box(rat(R(1,5))),True,80),8),ir(arct(box(rat(R(1,239))),True,80),-2))
    assert 0<q[0]<q[1]<UNIT<p[0]<p[1]<2*UNIT
    return q,p
ell,halfpi=constants()
def transpose(A):return [list(y) for y in zip(*A)]
def plus(*M):return [[total(x) for x in zip(*r)] for r in zip(*M)]
def scale(q,M):
    if type(q) is tuple:return [[mul(q,a) for a in r] for r in M]
    return [[times(q,a) for a in r] for r in M]
def mv(A,x):return [total(times(t,y) for y,t in zip(row,x) if t) for row in A]
def cp(A,U):return [[total(times(r,y) for r,y in zip(v,w) if r) for v in U] for w in (mv(A,u) for u in U)]
def outer(u,v):return [[rat(x*y) for y in v] for x in u]
def vecsum(*rows):return [sum(x) for x in zip(*rows)]
def axpy(u,v,c):return [x+c*y for x,y in zip(u,v)]
def testzero(x):assert all(t==O for t in x)
def realpd(C,label):
    assert C==transpose(C)
    M=[]
    for i,row in enumerate(C):
        v=[]
        for j,c in enumerate(row):
            l,h=box(c)
            assert h-l<=3
            v.append(l-(4*len(C) if i==j else 0))
        M.append(v)
    pd(M,label,True)
def subset(A,skip):return [[x for j,x in enumerate(r) if j not in skip] for i,r in enumerate(A) if i not in skip]
def readmat(data,name):
    q=data[name];assert len(q)==9 and all(len(v)==9 and all(len(w)==3 and all(type(x) is str for x in w) for w in v) for v in q)
    return [[tuple(R(x) for x in z) for z in row] for row in q]
e=[[int(i==j) for j in range(9)] for i in range(9)]
D=e[0];P=e[4];N=e[8];T=vecsum(e[1],e[3]);J=vecsum(e[5],e[7])
h=vecsum(D,P,T);d=vecsum(e[6],e[7]);t=vecsum(D,P,N);tm=axpy(D,vecsum(P,N),-1)
B=[D,P,N,T,vecsum(e[2],e[6]),J]
C=[vecsum(D,P),vecsum(D,N),T,vecsum(e[2],e[6]),J]
rev=[3*(i%3)+i//3 for i in range(9)]
def swap(X):return [[X[i][j] for j in rev] for i in rev]
def resh(X):return [[X[3*(i//3)+j//3][3*(i%3)+j%3] for j in range(9)] for i in range(9)]
def cols(X,Y):return [r+s for r,s in zip(X,Y)]
def checkmats(data):
    L,P0,Q0,Pr,Pi,Qr,Qi=[readmat(data,x) for x in ('L','P0','Q0','P1r','P1i','Q1r','Q1i')]
    realpd(L,'L')
    for Y in [P0,Q0,Pr,Pi,Qr,Qi]:assert swap(Y)==Y
    for Y in (P0,Q0,Pr,Qr):assert transpose(Y)==Y
    for Y in (Pi,Qi):assert transpose(Y)==scale(-1,Y)
    testzero([add(i,mul(k,j)) for i,j in zip(mv(P0,h),mv(P0,N))])
    testzero(mv(Q0,N))
    realpd(subset(P0,[0]),'P0');realpd(subset(Q0,[8]),'Q0')
    testzero([sub(i,mul(k,j)) for i,j in zip(mv(Pr,h),mv(Pi,N))])
    testzero([add(i,mul(k,j)) for i,j in zip(mv(Pi,h),mv(Pr,N))])
    testzero(mv(Qr,N));testzero(mv(Qi,N))
    for W,Z,z,name in [(Pr,Pi,0,'P1'),(Qr,Qi,8,'Q1')]:
        R0=cols(W,scale(-1,Z))+cols(Z,W)
        realpd(subset(R0,[z,z+9]),name)
    modes=[]
    for sg in (1,-1):
        a1=axpy(D,J,sg)
        E=plus(scale(-1,outer(a1,a1)),scale(-1,resh(plus(P0,scale(sg,Q0)))))
        if sg>0:
            v=[add(times(h[i],g),total(L[3*u+i//3][3*u+i%3] for u in range(3))) for i in range(9)]
            Y=[[times(R(-1,2),add(times(t[i],v[j]),times(t[j],v[i]))) for j in range(9)] for i in range(9)]
            E=plus(E,scale(a,outer(t,t)),Y)
        A=L if sg==1 else [[times(1 if (i//3==0)==(j//3==0) else -1,L[i][j]) for j in range(9)] for i in range(9)]
        F=swap(A);Y=scale(-1,resh(plus(Pr,scale(sg,Qr))));Z=scale(-1,resh(plus(Pi,scale(sg,Qi))))
        for mat in [E,A,F,Y,Z]:assert mat==transpose(mat)
        M0=plus(E,scale(R(1,2),plus(A,F)),Y)
        M1=plus(E,scale(times(R(1,2),a),A),scale(times(R(1,2),k),F),Z)
        assert swap(M0)==M0 and swap(Y)==Y and swap(Z)==scale(-1,Z)
        sy=B if sg>0 else C
        testzero(mv(cp(M0,sy),[1,1,0,1,0,0] if sg>0 else [1,0,1,0,0]))
        if sg>0:
            testzero(mv(cp(M0,sy),[0,0,1,0,0,0]))
        realpd(subset(cp(M0,sy),[0,2] if sg>0 else [0]),'diagonal slack')
        row=t if sg>0 else tm
        basis=[axpy(e[j],D,-row[j]) for j in range(1,9)]
        for m,w in [(M0,axpy(h,N,-2) if sg>0 else h),(M1,d)]:
            testzero(mv(cp(m,basis),w[1:]))
        # Derivative in log scale at the kernel is exactly zero, separately for both transcendental constants.
        for X in (Z,plus(A,scale(-1,F))):
            v=axpy(h,N,-2) if sg>0 else h
            assert cp(X,[v])[0][0]==O
        assert cp(Y,[d])[0][0]==O
        assert cp(plus(scale(a,A),scale(times(-1,k),F)),[d])[0][0]==O
        modes.append((sg,basis,[E,scale(R(1,2),A),scale(R(1,2),F),Y,Z]))
    return modes


# Degree-26 polynomial enclosures on each side of an integer center j in [0,14].
# Coordinates below use y=(theta/log(s/2))-j; hence |y|<=1/2.
DEG=26;LAST=14
LIMIT=10**8;ERR=10**27             # error removed on diagonal: 10^-15
assert 8*(R(12*LIMIT,factorial(DEG+1))+R(2*(DEG+1),10**28))<R(ERR,UNIT)
den=lcm(*(comb(DEG,r) for r in range(DEG+1)))
weights=[[comb(i,r)*(den//comb(DEG,r)) for r in range(i+1)] for i in range(DEG+1)]
def power(z,m):
    v=I
    for _ in range(m):v=mul(v,z)
    return v
def taylor(z):
    out=[(UNIT,UNIT)]
    for j in range(DEG+2):out.append(di(im(out[-1],z),j+1))
    return out
ep=taylor(ell);trig=taylor(halfpi)
def polynomials(mats,sg,basis,j):
    u=basis[:]
    if j in [0,1]:
        v=d if j==1 else (axpy(h,N,-2) if sg>0 else h)
        assert sum(x*y for x,y in zip(v,t if sg>0 else tm))==0
        pivot=next(m for m in range(1,9) if v[m])
        u=[v]+[x for i,x in enumerate(u,1) if i!=pivot]
    E,A,Bneg,Y,Z=[cp(q,u) for q in mats]
    A=scale(power(a,j),A);Bneg=scale(power(k,j),Bneg)
    out=[[[0]*8 for _ in range(8)] for _ in range(DEG+1)]
    for ii in range(8):
        for jj in range(ii,8):
            c,l,r,y,z=[box(m[ii][jj]) for m in [E,A,Bneg,Y,Z]]
            assert sum(max(abs(v) for v in w) for w in (c,l,r,y,z))<=LIMIT*UNIT
            shift=int(j<2)*(int(ii==0)+int(jj==0))
            for n in range(DEG+1):
                m=n+shift
                # The exact missing coefficients are checked in checkmats.
                u1=im(ep[m],ia(l,ir(r,(-1)**m)))
                t1=im(trig[m],[y,z,ir(y,-1),ir(z,-1)][(j+m)%4])
                q0=ia(u1,t1)
                if m==0:q0=ia(q0,c)
                assert 0<=q0[1]-q0[0]<=UNIT//10**28
                out[n][ii][jj]=out[n][jj][ii]=q0[0]
    return out
def bernstein(poly,direction):
    # polynomial matrices on z in [0,1], y=direction*z/2
    Z=[[(t*direction**r)//(1<<r) for row in Q for t in row] for r,Q in enumerate(poly)]
    ans=[]
    for W in weights:
        row=[sum(w*Z[r][t] for r,w in enumerate(W)) for t in range(64)]
        for j in range(8):row[9*j]-=den*ERR
        ans.append(row)
    return ans
def bisect(P):
    # Both subdivisions are scaled by 2^DEG, preserving positivity exactly.
    a=P;U=[];V=[]
    for n in range(DEG+1):
        U.append([s<<(DEG-n) for s in a[0]])
        V.append([s<<(DEG-n) for s in a[-1]])
        if len(a)>1:a=[[x+y for x,y in zip(u,v)] for u,v in zip(a,a[1:])]
    return U,V[::-1]
def testbern(P,level=0):
    try:
        for row in P:
            pd([row[i:i+8] for i in range(0,64,8)],'Bernstein',True)
        return 1,level
    except AssertionError:
        if level>=18:raise
        u,v=bisect(P)
        n,k0=testbern(u,level+1);m,k1=testbern(v,level+1)
        return n+m,max(k0,k1)
def whole(modes):
    cases=0
    for sg,basis,mats in modes:
        E,A,Bneg,Y,Z=[cp(q,basis) for q in mats]
        for b1,b2 in product([-1,1],repeat=2):
            realpd(plus(E,scale(power(a,LAST),A),scale(b1,Y),scale(b2,Z)),'tail')
        leaves=0;depth=0
        for j in range(LAST+1):
            poly=polynomials(mats,sg,basis,j);dirs=([1] if j==0 else [-1] if j==LAST else [-1,1])
            for direction in dirs:
                try:n,d0=testbern(bernstein(poly,direction))
                except AssertionError:
                    print('FAILED at sign',sg,'center',j,'direction',direction,flush=True);raise
                leaves+=n;depth=max(depth,d0)
        print('sign',sg,'intervals',2*LAST,'leaves',leaves,'max depth',depth,'PD coefficient matrices',leaves*(DEG+1),'and four PD tail corners',flush=True)
        cases+=leaves*(DEG+1)
    return cases
def tamper(data):
    from copy import deepcopy
    for label,i,j in [('Q1i',0,1),('L',0,0),('P0',0,0)]:
        q=deepcopy(data);q[label][i][j][0]=str(R(q[label][i][j][0])-2)
        try:checkmats(q)
        except AssertionError:print('tamper rejected',label,i,j,flush=True)
        else:raise ArithmeticError('tamper accepted')
    W=[[int(i%9==0) for i in range(64)] for _ in range(DEG+1)]
    W[0][0]=-1
    try:testbern(W,18)
    except AssertionError:print('tamper rejected negative Bernstein endpoint')
    else:raise ArithmeticError('negative endpoint accepted')
def _load_json_strict(path):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    return json.loads(Path(path).read_text(encoding='utf-8'),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    data=_load_json_strict('checks/control_kernel.json')
    print('log interval / 1e42',ell,'pi/2 interval / 1e42',halfpi,flush=True)
    modes=checkmats(data)
    print('PASS exact cubic nullspaces, gradients, projection, Hermitian and diagonal real forms',flush=True)
    count=whole(modes)
    print('PASS continuum over all positive ratios, coefficient PD count',count,flush=True)
    tamper(data)
    print('PASS unsigned control f<=s, exact certificate')

