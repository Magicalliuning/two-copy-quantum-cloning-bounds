"""Pair of cubic blocks. x fixed, perturbation in a physical off-diagonal block."""
import numpy as np
import sys
from adversary import S,G,norm,joint,normalized
from cayley import independent
k=2/S
idx=lambda a,b,r:4*a+2*b+r
sw=np.arange(8).reshape(2,2,2).swapaxes(0,1).ravel()
V=np.array([[idx(a,b,b) for b in (0,1)]+[idx(1-a,a,1-a)] for a in (0,1)])
ev=np.zeros(8);ev[V]=[[1,k,k],[k,1,k]]
high=np.zeros(8);high[V[:,:2]]=1
x=np.array([1.,1.,k])
def rotation(t):return np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
def forms(T):
    Z=np.eye(64).reshape(64,8,8)
    def P(Z,T):
        A=Z-Z[:,sw][:,:,sw]
        f=np.einsum('aij,bij,i->ab',A,A,ev)
        f+=2*G*np.einsum('aij,bij,i->ab',Z,Z,high)
        K=np.einsum('aigjd,ij,g->agd',Z[:,V].reshape(64,2,3,2,4),T,x)
        f-=G*np.einsum('agd,bgd->ab',K,K)
        return f
    M=(Z[:,sw]-Z[:,:,sw])[:,V][:,:,:,V]
    N=np.einsum('aigjh,tj->aigth',M,T)
    C=np.einsum('aigth,btgih,g,h->ab',N,N,x,x,optimize=True)
    return P(Z,T),P(Z.transpose(0,2,1),T.T),C
def make(T,ratio,Z,sgn):
    # Independent physical construction with p=4 and two disjoint private pairs.
    B=np.eye(8)[:,V.ravel()]
    rot=np.kron(np.kron(T,T),np.eye(2))
    U=rot@B@np.kron(T.T,np.eye(3))
    ij=np.arange(16).reshape(4,4)[:,:2].ravel()
    kl=ij+2
    A=np.zeros((16,12))
    A[np.ix_(ij,[0,1,2,6,7,8])]=B
    A[np.ix_(kl,[3,4,5,9,10,11])]=U
    W=np.zeros((16,16),dtype=complex)
    W[np.ix_(ij,kl)]=Z@rot.T*(1. if sgn==1 else 1j)
    W-=W.conj().T
    X=np.diag(np.r_[x,ratio*x])
    return A,W,X
def test():
    from scipy.linalg import expm
    rng=np.random.default_rng(325551)
    worst=0
    for j in range(32):
        T=rotation(rng.random()*np.pi)
        H,J,C=forms(T)
        Z=rng.standard_normal((8,8))
        ratio=rng.uniform(.1,1.1)
        for sign in [1,-1]:
            A,W,X=make(T,ratio,Z,sign)
            Y=normalized(X)
            def q(t):return norm(X)**2*(S-joint(expm(t*W)@A,Y,der=False)[0])
            assert abs(q(0))<3.e-14
            h=3.e-4
            d=(16*q(h)-q(2*h)-15*q(0))/(12*h*h)
            v=Z.ravel()@(H+ratio**2*J-2*sign*ratio*C)@Z.ravel()
            diff=abs(v-d)/max(1.,abs(v));worst=max(diff,worst)
    print('FD worst',worst,flush=True);assert worst<1e-7
def grid():
    for t in [0,.01,.1,.2,.3,.4,.5,.6,.72,np.pi/4]:
        A,B,C=forms(rotation(t))
        print('t',round(t,4),'rank A',np.linalg.matrix_rank(A,tol=1e-9), 'rank C',np.linalg.matrix_rank(C,tol=1.e-9))
        for sg in (1,-1):
            sc=[]
            for r in [0,.01,.1,.3,k,.5,.75,.9,.99,1]:
                e=np.linalg.eigvalsh(A+r*r*B-2*sg*r*C)
                sc.append((int(sum(abs(e)<1.e-10)),round(float(min(e)) if min(e)<-1e-9 else float(e[e>1e-10].min()),7)))
            print(' ',sg,sc,flush=True)
if __name__=='__main__':test();grid()

