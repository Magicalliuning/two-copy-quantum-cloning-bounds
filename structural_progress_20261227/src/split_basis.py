"""Integer symmetrized coordinate basis for fitting split transmission duals.
These routines are used only to design matrices; exact_split.py rechecks them."""
from split_contacts import *
from math import lcm,gcd
from functools import lru_cache
import sympy as sy
import time
def integer(M,rtol=1e-5):
    if M.size==0:return M.astype(np.int64)
    r=np.rint(M)
    assert abs(M-r).max()<rtol and abs(r).max()<2**52
    return r.astype(np.int64)
def fromsym(H):
    m=lcm(*(int(q.q) for q in H))
    return np.array(m*H,dtype=np.int64)
def basisexact(C):
    B=sy.Matrix(C).nullspace()
    return np.column_stack([fromsym(t) for t in B]) if B else np.zeros((C.shape[1],0),dtype=np.int64)
@lru_cache(None)
def proj(j):
    D=sy.Matrix(N0[j]).T.columnspace()
    D=sy.Matrix.hstack(*D);H=sy.eye(64)-D*(D.T*D).inv()*D.T
    return fromsym(H)
def independent(A):
    m=A.shape[0]
    flat=A.reshape(m,-1)
    rng=np.random.default_rng(671845)
    # Filter the spanning family with a deterministic sketch, then keep original columns.
    y=flat.astype(float)@rng.standard_normal((flat.shape[1],min(180,m)))
    nz=np.linalg.norm(y,axis=1)>1.e-10
    W0=y[nz];W0/=np.linalg.norm(W0,axis=1)[:,None]
    _,R0,V0=la.qr(W0.T,pivoting=True,mode='economic')
    d=sum(abs(np.diag(R0))>1e-7)
    return A[np.where(nz)[0][V0[:d]]]
def axes(n):
    j=np.arange(2**n).reshape([2]*n)
    A=np.zeros((1,)) # constructed by permuting tensor factors
    cols=np.array([j.transpose(p).ravel() for p in permutations(range(n))])
    A=np.eye(2**n,dtype=np.int64)[cols]
    return independent(A+A.transpose(0,2,1))
def span(M):
    H=independent(M)
    for mat in H:mat//=np.gcd.reduce(mat.ravel())
    return H
def coords():
    Z=axes(6)
    HH=[WI@proj(j)@WI.T for j in (0,1)]
    def prod(z,A):return integer(z.astype(float)@A.astype(float)@z.T.astype(float))
    B=span(Z+prod(FI,Z))
    A1=span(prod(HH[0],Z));A2=span(prod(HH[1],Z))
    H1=PH2.astype(float)@A1.astype(float)@(2*np.eye(64)-PH2)
    X=span(integer(H1+H1.transpose(0,2,1)))
    t=np.kron(np.eye(4,dtype=int),WI[:8,:8])
    L=span(prod(t,axes(5)))
    def cv(A,sgn):return np.stack([prod(WI.T,-RI@A-sgn*sig*A) for sig in [1,-1]],axis=1)
    sizes=list(map(len,(B,B,L,A1,A2,X)));n=sum(sizes)
    print('coordinates',sizes,'total',n,'projector scale',[int(max(proj(j).diagonal())) for j in (0,1)],flush=True)
    end=np.cumsum([0]+sizes)
    def embed(A,i,j):
        V=np.zeros((n,)+A.shape[1:],dtype=np.int64)
        V[end[i]:end[j]]=A
        return V
    return [embed(prod(WI.T,B),0,1),embed(B,1,2),embed(L,2,3),embed(np.concatenate([cv(A1,1),cv(A2,-1)]),3,5),embed(prod(WI.T,X),5,6)]
def extend(Z,extra=0):
    # On high/low vectors known to lie in ker(I2 x L), both U slacks vanish.
    kerL=Z['L'][0];I=np.eye(64,dtype=np.int64)
    T=np.kron(np.eye(2,dtype=np.int64),kerL)
    for j,name in enumerate('pm'):
        for side in [PH2,2*I-PH2]:
            U=T@basisexact(np.vstack([N0[j],side])@T)
            print('new',name,len(U.T),flush=True)
            for side0 in 'pm':
                tag='U'+name+side0
                Z[tag]=np.concatenate([Z[tag],np.stack([U,U*0])],axis=2)
    for k,H in Z.items():
        A=H[0]+u*H[1]
        _,q,r=la.qr(A/np.maximum(1.e-13,np.linalg.norm(A,axis=0))[None,:],pivoting=True,mode='economic')
        rk=sum(abs(np.diag(q))>1.e-8)
        Z[k]=H[:,:,r[:rk]]
    print('contacts',[(k,a.shape[-1]) for k,a in Z.items()],flush=True)
    return Z
if __name__=='__main__':
    Z=extend(candidates())
    diagnostic('checks/split_10_1000.npz',Z)
    a=coords()
    print('coordinate heights',[abs(i).max() for i in a],flush=True)
    np.savez('tmp/split_basis.npz',**dict(zip(['P','Q','L','U','X'],a)))

