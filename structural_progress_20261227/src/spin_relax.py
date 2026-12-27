"""Continuous SU(2) reduction of physical three-spin Hilbert-Schmidt arrays.
Two choices of conjugation define the paired arrays. Independent of any
noncommuting generator or external certificate.
"""
from functools import reduce
from itertools import combinations_with_replacement
import numpy as np
import scipy.linalg as la,scipy.sparse as sp
from control_dual import pack,S,G
import clarabel as cb
kron=lambda *a:reduce(np.kron,a)
e=np.array([[0.,1.],[-1.,0.]])
I=np.eye(2);I8=np.eye(8);Y=kron(e,e,e)
F=np.eye(64).reshape(8,8,64).swapaxes(0,1).reshape(64,64)
R=kron(Y,Y)
W=kron(I8,Y)
L=np.zeros((2,2,8,8));V=np.zeros_like(L)
for i in range(2):
    for j in range(2):
        for u in range(4):
            L[i,j,4*i+u,4*j+u]=1
            V[i,j,4*i+u,4*j+(u//2)+2*(u%2)]=1
L=L.reshape(2,2,64);V=V.reshape(2,2,64)
p=(L[0,0]+L[1,1])/2
kill=np.stack([L[0,0]-L[1,1],L[0,1],L[1,0]])
# Bell projection on first and reference, in spin-flipped reference basis
b=kron(np.outer(e.ravel(),e.ravel()),I).ravel()
def shape(A):return A.reshape(8,8,8,8).swapaxes(1,2).reshape(64,64)
def phys(H,Q,g=G):
    r=sum(V[i,j]@Q@V[j,i] for i in range(2) for j in range(2))
    v=p@H@b/4
    return r+4*g*v,r,v,p@H@p
def sample(A,x):
    k=len(x);p0=len(A)//4
    Z=A.reshape(4,p0,2,k).transpose(2,0,1,3)[::-1].copy()*np.sqrt(x)
    Z[1]*=-1
    Z=Z.reshape(8,p0,k)
    E=(Z.conj().transpose(0,2,1)[:,None]@Z[None,:]).reshape(64,k*k)
    H=(E.conj()@E.T).real;Q=(E.conj()@E.conj().T).real
    return H,Q
M=sum(kron(*([I]*i+[np.array([[0.,1.],[0.,0.]])]+[I]*(5-i))) for i in range(6))
def restrict(j,sgn,extra=None):
    inds=np.array([t for t in range(64) if t.bit_count()==3-j])
    T=[M,F-sgn*np.eye(64)]
    if extra is not None:T.append(extra)
    return np.eye(64)[:,inds]@la.null_space(np.vstack(T)[:,inds],rcond=1e-9)
def chain(U,j):
    W=[U]
    for l in range(1,2*j+1):W.append((M.T@W[-1])/np.sqrt(l*(2*j-l+1)))
    return W
def generate():
    # H+Q_s,H-Q_s positive. The second annihilates the real x component.
    blocks=[];lines=[]
    for et in [1,-1]:
        f=kill if et==1 else np.vstack([kill,p])
        for j in range(4):
            for parity in [-1,1]:
                a=restrict(j,parity,f@W.T);d=a.shape[1]
                if not d:continue
                lines.extend((len(blocks),i,jj) for i,jj in combinations_with_replacement(range(d),2))
                blocks.append((d,et,chain(a,j)))
    return blocks,lines
raw,idx=generate();nv=len(idx)
test=[U for j in range(4) for sign in [-1,1] if (U:=restrict(j,sign)).shape[1]]
def expand(x,debug=False):
    mm=[np.zeros((d,d)) for d,_,__ in raw]
    for v,(a,i,j) in zip(x,idx):mm[a][i,j]=mm[a][j,i]=v
    H=0;Q=0
    for mat,(d,et,rr) in zip(mm,raw):
        add=sum(A@mat@A.T for A in rr)
        H=H+add;Q=Q+et*add
    H=W.T@H@W;Q=W.T@Q@W@R
    if debug:
        for m in (H,Q):
            assert abs(kill@m).max()<1e-7 and abs(F@m@F-m).max()<1e-7 and abs(m-m.T).max()<1e-7
        assert abs(p@(H-Q)).max()<1e-7
    return mm,H,Q
def program(x,debug=False):
    mm,H,Q=expand(x,debug)
    C=W@shape(H)@W.T;D=shape(Q)
    for U in test:
        mm.extend([U.T@C@U,U.T@D@U])
    a,r,v,t=phys(H,Q)
    if debug:
        print('physical',a,r,v,'excess',a-S,'norm',t)
        for name,q in [('H+Q',H+Q),('H-Q',H-Q),('GC',C),('GD',D)]:
            print(name,'mineig',np.linalg.eigvalsh(q)[0])
        print('S0 order',np.linalg.norm(C@M-M@C),np.linalg.norm(D@M-M@D))
        print('F order',np.linalg.norm(C@F-F@C),np.linalg.norm(D@F-F@D))
    return mm,t,a
def solve():
    print('blocks',[(d,e,len(l)) for d,e,l in raw],'nv',nv,'out',[u.shape[1] for u in test],flush=True)
    mm,L,f=zip(*(program(v) for v in np.eye(nv)))
    A=np.array([np.concatenate(([L[i]],*[-pack(z) for z in mm[i]])) for i in range(nv)]).T
    bb=np.zeros(len(A));bb[0]=1
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(U)) for U in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-10;ss.max_iter=200
    prob=cb.DefaultSolver(sp.csc_matrix((nv,nv)),-np.array(f),sp.csc_matrix(A),bb,cs,ss)
    sol=prob.solve();x=np.array(sol.x)
    print('status',sol.status,sol.iterations,sol.obj_val,sol.z[0])
    yy=program(x,True)[0]
    for j,v in enumerate(yy): print(j,np.round(np.linalg.eigvalsh(v),7))
    _,H,Q=expand(x)
    np.savez('checks/spin_relax.npz',H=H,Q=Q,primal=x,dual=sol.z)
def check():
    from adversary import cubic,joint,rand,qr
    rng=np.random.default_rng(811294)
    for im in (0,1):
        for it in range(5):
            A=qr(rand(rng,(12,12),im));x=rng.uniform(0.,1.,6);x/=np.linalg.norm(x)
            H,Q=sample(A,x)
            assert np.max(np.abs(np.array(phys(H,Q)[:3])-joint(A,np.diag(x),der=False)))<1e-10
            for m in (H+Q,H-Q,shape(H),shape(Q)):assert np.linalg.eigvalsh(m)[0]>-1e-10
            assert abs(kill@H).max()<1e-10 and abs(p@(H-Q)).max()<1e-10
    A,X=cubic(4);H,Q=sample(A,X.diagonal());print('reference',phys(H,Q))
    # Orthogonal projection onto all angular momentum blocks.
    x=[]
    for d,et,U in raw:
        z=W@(H+et*Q@R)@W.T/2
        y=sum(a.T@z@a for a in U)/len(U)
        x.extend(y[i,j] for i,j in combinations_with_replacement(range(d),2))
    a,t,f=program(x,True)
    print('projected minimum',min(np.linalg.eigvalsh(m)[0] for m in a))
    assert abs(t-1)<1e-9 and abs(f-S)<1e-9 and min(np.linalg.eigvalsh(m)[0] for m in a)>-1e-9
if __name__=='__main__':check();solve()
