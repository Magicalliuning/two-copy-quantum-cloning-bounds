"""Exact exclusion of every unsigned realization of the old signed compression,
its negative, and arbitrary direct sums, with a uniform operator-norm margin.
Standard library only. Zero floating point. Discovery solver not used for checking.
"""
from pathlib import Path
from fractions import Fraction as F
import json,sys,copy
from port_certificate import lo,hi,gamma_hi
from itertools import product
def eye(n):return [[F(int(i==j)) for j in range(n)] for i in range(n)]
def tr(A):return sum(A[j][j] for j in range(len(A)))
def transpose(A):return list(map(list,zip(*A)))
def mul(A,B):
    C=transpose(B)
    return [[sum((x*y for x,y in zip(a,b)),F(0)) for b in C] for a in A]
def scale(A,t):return [[t*v for v in row] for row in A]
def plus(*As):return [[sum(v) for v in zip(*rr)] for rr in zip(*As)]
def sub(A,B):return plus(A,scale(B,-1))
def kron(A,B):return [[a*b for a in ar for b in br] for ar in A for br in B]
def diag(A):return [A[i][i] for i in range(len(A))]
def inverse(A):
    n=len(A);I=eye(n);M=[r+s for r,s in zip(A,I)]
    for j in range(n):
        p=next(r for r in range(j,n) if M[r][j])
        M[p],M[j]=M[j],M[p]; a=M[j][j]
        M[j]=[x/a for x in M[j]]
        for r in range(n):
            if r==j:continue
            a=M[r][j]
            if a:M[r]=[x-a*y for x,y in zip(M[r],M[j])]
    B=[r[n:] for r in M];assert mul(A,B)==I
    return B
def pos(A):
    assert A==transpose(A)
    B=[r[:] for r in A];out=[]
    for i in range(len(A)):
        v=B[i][i];assert v>0,('not PD at index',i)
        out.append(v)
        for j in range(i+1,len(A)):
            q=B[i][j]/v
            for l in range(j,len(A)):
                B[j][l]-=q*B[i][l]
    return out
def blk(A,i,j):
    d=len(A)//2;return [a[d*j:d*(j+1)] for a in A[d*i:d*(i+1)]]
def phi(V):return sub(kron(eye(2),scale(plus(blk(V,0,0),blk(V,1,1)),2)),V)
def data():
    j=json.loads(Path('checks/signed_input.json').read_text())
    assert (j['m'],j['dp'],j['n_neg'])==(4,2,1)
    G=scale(j['G_int'],F(1,j['G_denom'])); assert G==scale(transpose(G),-1)
    X=scale(j['X_int'],F(1,j['X_denom']));assert X==transpose(X)
    I=eye(8);A=mul(inverse(sub(I,G)),plus(I,G));assert mul(transpose(A),A)==I
    T=[[(1 if i%2 else -1)*t for t in I[(i%4//2)*4+(i//4)*2+i%2]] for i in range(8)]
    R=mul(mul(transpose(A),T),A)
    assert R==transpose(R) and mul(R,R)==I
    P=scale(sub(I,R),F(1,2));assert mul(P,P)==P and tr(P)==4
    r=sum(tr(mul(H,H)) for H in (mul(X,blk(R,i,j)) for i,j in product(range(2),repeat=2)))/tr(mul(X,X))
    K=scale(plus(blk(A,0,0),blk(A,1,1)),F(1,2));Z=mul(K,X)
    v=tr(mul(Z,transpose(Z)))/tr(mul(X,X))
    assert r+(16/(hi-1))*v-hi>F(44,10000)
    return P,X,r
def params(V_num,d,opbound):
    assert d>0 and len(V_num)==8 and all(len(row)==8 for row in V_num)
    V=scale(V_num,F(1,d));U=sub(scale(eye(8),4),phi(V))
    pv,pu=pos(V),pos(U)
    Q,W=inverse(U),inverse(V)
    C=sub(Q,W)
    c=scale(eye(8),opbound)
    lip=pos(plus(c,C))+pos(sub(c,C))
    return Q,W,min(pv+pu),min(lip)
def mix(Pa,Pb,Qb,Wb):
    Ra=sub(eye(8),scale(Pa,2));Rb=sub(eye(8),scale(Pb,2))
    H=sub(eye(8),Pa)
    pairs=list(product((0,1),repeat=2))
    T=plus(*(kron(blk(Ra,i,j),blk(Rb,j,i)) for i,j in pairs))
    V=plus(*(kron(blk(Pa,i,j),blk(Qb,i,j)) for i,j in pairs),
           *(kron(blk(H,i,j),blk(Wb,i,j)) for i,j in pairs))
    return plus(T,scale(V,2*gamma_hi))
def permute(A):
    idx=[i%4*4+i//4 for i in range(16)]
    return [[A[i][j] for j in idx] for i in idx]
def report(x):
    return str((x*10**8).__floor__())+'/10^8 (lower floor)'
def verify(inp,show=True):
    P,X,r=data();N=[P,sub(eye(8),P)]
    opbound=F(145,100); fbound=F(50511,10000)
    assert len(inp['V_num'])==2
    params_list=[]
    for sign,M in enumerate(inp['V_num']):
        Q,W,piv,lip=params(M,inp['den'],opbound)
        params_list.append((Q,W))
        if show:print('sign',sign,'dual min LDL pivot',report(piv),'norm gap min pivot',report(lip))
    for a,b in [(0,0),(0,1),(1,1)]:
        D=mix(N[a],N[b],*params_list[b]); E=permute(mix(N[b],N[a],*params_list[a]))
        upper=scale(plus(D,E),F(1,2))
        piv=pos(sub(scale(eye(16),fbound),upper))
        if show:print('pair',a,b,'full tensor positive pivots',len(piv),'minimum',report(min(piv)))
    radius=F(1,100)
    near=fbound+(8+4*gamma_hi*opbound)*radius
    assert near<lo-F(1,125)
    if show:print('unperturbed f <',fbound,'delta <=',radius,'robust gap > 1/125 (strict), floor',report(lo-near))
    return True
def fixed():
    P,X,r=data();D=kron(eye(2),X);den=tr(mul(X,X))
    for name,P0 in [('original',P),('opposite',sub(eye(8),P))]:
        d=json.loads(Path('checks/dual_'+name+'.json').read_text())
        Q,W,*_=params(d['V_num'],d['den'],F(100000))
        B=mul(mul(D,P0),D);H=sub(mul(D,D),B)
        v=(tr(mul(B,Q))+tr(mul(H,W)))/(2*den)
        f=r+4*gamma_hi*v
        assert f<F(45181,10000) and v<F(72641,100000)
        print(name,'fixed X unsigned v <',str((v*10**9).__ceil__())+'/10^9','f <',str((f*10**9).__ceil__())+'/10^9')
if __name__=='__main__':
    assert __debug__
    inp=json.loads(Path('checks/multi_10000.json').read_text())
    verify(inp)
    fixed()
    for tag in ['nonsymmetric','negative','identity','shrink']:
        z=copy.deepcopy(inp)
        if tag=='nonsymmetric':z['V_num'][0][0][2]+=1
        if tag=='negative':z['V_num'][1][0][0]=-1
        if tag=='identity':z['V_num'][0]=[[10000*int(i==j) for j in range(8)] for i in range(8)]
        if tag=='shrink':z['den']*=2
        try:verify(z,False)
        except AssertionError:print('tamper rejected:',tag)
        else:raise ArithmeticError(tag)
    print('PASS zero-float lift bound, fixed X, arbitrary X, mixed direct sums and robustness')
