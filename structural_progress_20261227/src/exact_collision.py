"""Fourth-order calculation at two identical cubic copies.
The noncommuting quantities are real symmetric variations of 3 local parameters.
All arithmetic is integral with a final 3-dimensional algebraic number field.
Use --objects to force unbounded integer matrix products.
"""
from exact_cubic import zero,one,s,k,g4,mul,add,sub,times
from exact_hessian import inteval,inv,sign
from fractions import Fraction as Q
import numpy as np
from math import comb
from itertools import product
import sys
if not __debug__: raise RuntimeError('run without -O')
dt=object if '--objects' in sys.argv else np.int64
def eye(n):return np.eye(n,dtype=dt)
def zeros(n,m):return np.zeros((n,m),dtype=dt)
def kron(*args):
    t=args[0]
    for a in args[1:]:t=np.kron(t,a)
    return t
def zmat(x,im=False):
    a=np.zeros((2,*x.shape),dtype=dt);a[int(im)]=x
    return a
def mm(A,B):return np.stack([A[0]@B[0]-A[1]@B[1],A[0]@B[1]+A[1]@B[0]])
def adj(A):return np.stack([A[0].T,-A[1].T])
def ip(A,B):return int((A*B).sum())
def Iprod(A):return np.stack([np.kron(eye(2),t) for t in A])
def trace1(A):return A[:,:8,:6]+A[:,8:,6:]
def J(A):return A.reshape(2,2,6,2,6).swapaxes(2,4).reshape(2,12,12)
def jet(A,n=4):
    d=A.shape[1];L=[zmat(eye(d))]
    for _ in range(n):L.append(mm(L[-1],A))
    return L
N=np.array([[1,0],[0,-1]],dtype=dt)
H=np.array([[0,1],[1,0]],dtype=dt)
Sk=N@H
assert np.array_equal(Sk,-H@N)
V=zmat(kron(eye(8)[:,[0,3,5,4,7,2]],eye(2)))
sw=np.arange(16).reshape(2,2,4).transpose(1,0,2).ravel()
def start(label):
    # L=weight, A=real spin tilt, B=imaginary spin tilt
    GO=zmat(zeros(16,16));GI=zmat(zeros(12,12))
    for t,a,q in [('A',-Sk,N),('B',H,H)]:
        if t not in label:continue
        GO+=zmat(kron(a,eye(2),eye(2),q)+kron(eye(2),a,eye(2),q),t=='B')
        GI-=zmat(kron(a,eye(3),q),t=='B')
    assert not np.any(GO+adj(GO)) and not np.any(GI+adj(GI))
    O=jet(GO);I=jet(GI)
    U=[sum(comb(j,i)*mm(mm(O[i],V),I[j-i]) for i in range(j+1)) for j in range(5)]
    return U
cache={z:start(z) for z in ['','LB','AB','L','A','B']}
def witness_basis():
    for n in [8,3]:
        for a in range(n):
            for b in range(a+1,n):
                X=zeros(n,n);X[a,b]=1;X[b,a]=-1
                T=zmat(kron(X,Sk),True)
                if n==8:yield T,zmat(zeros(6,6))
                else:yield zmat(zeros(16,16)),T
axes=list(witness_basis())
nil=tuple(z*0 for z in axes[0])
def plus(X,Y,c=1):return tuple(a+c*b for a,b in zip(X,Y))
def fourth(label,T):
    W,B=T
    assert not np.any(W+adj(W)) and np.array_equal(B,B.transpose(0,2,1))
    A=cache[label]
    U=A[:3]+A[3:]
    for j in [2,3,4]:U[j]=A[j]+j*(j-1)*mm(W,A[j-2])
    U[4]+=12*mm(W,mm(W,V))
    R=[];L=[]
    for j in range(5):
        R.append(sum(comb(j,i)*mm(adj(U[i]),U[j-i][:,sw]) for i in range(j+1)))
        L.append(trace1(U[j]))
    rr=[];vv=[];xx=6*ip(2*B,2*B)
    for a in [0,1,-1]:
        D=np.diag(np.array([1,1,a],dtype=dt))
        X=[zmat(kron(D,eye(2))),zmat(kron(D,N))*int('L' in label),2*B]
        M=[Iprod(x) for x in X]
        P=[];K=[]
        for j in range(5):
            P.append(sum(comb(j,i)*mm(R[j-i],M[i]) for i in range(min(j+1,3))))
            K.append(sum(comb(j,i)*mm(L[j-i],X[i]) for i in range(min(j+1,3))))
        rr.append(sum(comb(4,i)*ip(P[i],J(P[4-i])) for i in range(5)))
        vv.append(sum(comb(4,i)*ip(K[i],K[4-i]) for i in range(5)))
    return sub(times(4,sub(times(xx,s),inteval(*rr))),mul(g4,inteval(*vv)))
def eliminate(A):
    L=[row[:] for row in A];n=len(L);rank=0
    for i in range(n-1):
        d=L[i][i]
        if d==zero:
            assert all(v==zero for v in L[i][i:])
            continue
        assert sign(d)>0
        rank+=1;w=inv(d)
        for j in range(i+1,n):
            if L[i][j]==zero:continue
            a=mul(w,L[i][j])
            for r in range(j,n):
                L[j][r]=sub(L[j][r],mul(a,L[i][r]))
    return rank,L[-1][-1]
def check():
    assert len(axes)==31
    print('backend',dt,'directions',len(axes),flush=True)
    assert all(fourth(j,nil)==zero for j in ['','L','A','B'])
    diag=[fourth('',x) for x in axes];n=len(diag)
    M=[[zero]*(n+1) for _ in range(n+1)]
    for i in range(n):
        M[i][i]=times(2,diag[i])
        for j in range(i):
            M[i][j]=M[j][i]=sub(sub(fourth('',plus(axes[i],axes[j])),diag[i]),diag[j])
        if i%10==0:print('quadratic row',i,flush=True)
    for label in ['LB','AB']:
        f=fourth(label,nil)
        M[n][n]=times(2,f)
        for j,v in enumerate(axes):
            a=fourth(label,v);b=fourth(label,plus(nil,v,-1))
            assert add(a,b)==times(2,add(diag[j],f))
            M[j][n]=M[n][j]=sub(sub(a,diag[j]),f)
        rank,q=eliminate(M)
        # 2*4*24 times the true quartic, and ||[N,H]||_F²=8.
        v=times(Q(1,2*4*24*8),q)
        assert sign(v)>0,(label,rank,v)
        print(label,'normal rank',rank,'factor in Q[s]',','.join(map(str,v)),flush=True)
        p=0;h=10**11
        while h-p>1:
            t=(h+p)//2
            if sign(sub(v,times(Q(t,10**9),one)))>0:p=t
            else:h=t
        print('floor(1e9*coefficient)',p,flush=True)
        assert sign(sub(v,times(Q(p,10**9),one)))>0 and sign(sub(v,times(Q(h,10**9),one)))<0
        B=[r[:] for r in M];B[n][n]=sub(B[n][n],times(2,q))
        assert sign(eliminate(B)[1])<0
        print('tamper rejected',label,flush=True)
    print('PASS both relaxed quartic coefficients strictly positive',flush=True)
if __name__=='__main__':
    check()

