"""Independent POVM and block-spin contractions. Numerical index checks only."""
import numpy as np
from transfer_check import J,pair_test
from reduced import sing,kron
from spin_transfer import dagger,gram,trace_product
from adversary import norm,qr,rand,joint,S,G
if not __debug__:raise RuntimeError('run without -O')
def tensor(A,B):return np.kron(A,B)
def subrows(Z):return np.vsplit(Z,2)
def gram_sing(Z):
    a,b=subrows(Z)
    return gram(np.hstack([b,-a]))/2
def unbiased(Z):
    H=Z.reshape(2,-1)
    _,V=np.linalg.eigh(H@dagger(H))
    return np.array([[1.,1.],[1.,-1.]])@dagger(V)/np.sqrt(2)
def apply(U,X,F,Pr,O,aux):
    k=len(X);p=len(U)//4
    Z=(U[:2*p,:k]+U[2*p:,k:])@X/2
    f,r,v=joint(U,X,der=False)
    swap=sing(U);D=kron(X);Y=np.diag(np.sqrt(D.diagonal()))
    h=norm(Y@(swap-J(swap))@Y)**2/2
    cost=0.;target=0.;T=0;C=0;inprod=0;agreement=0
    for B,P,H in zip(F,Pr,O):
        A=kron(B)@Z
        Z0=tensor(H,np.eye(p))@A@P
        W,R=subrows(Z0)
        L,w,V=np.linalg.svd(R@dagger(W));Q=L@V
        M=(W+dagger(Q)@R)/2
        R0=tensor(dagger(H),np.eye(p))@np.vstack([M,Q@M])
        cost+=norm(A-R0)**2
        inprod+=trace_product(R0,A)
        target+=norm(Z0)**2/2+w.sum()
        T=T+tensor(dagger(H)@np.diag([1.,-1.])@H,P)
        C=C+gram_sing(R0)
        agreement+=norm(A@P)**2
    ptr=C[:k,:k]+C[k:,k:]
    errs=[norm(gram(np.vstack(F))-np.eye(p)),norm(sum(Pr)-np.eye(k)),norm(T-dagger(T)),
         norm(T@D-D@T),norm(gram(T)-np.eye(2*k)),norm(C+T@C@T-kron(ptr)),
         abs(cost+target-v),abs(inprod-target),max(0.,target-agreement),max(0.,r+4*h+4*G*target-S)]
    err=0.
    if aux:
        r1,t1,v1=pair_test(swap,T@swap@T,C,T@C@T,D)
        err=max(abs(r1-r-4*h),target-t1,t1-v1,0.)
    assert max(errs)<5.e-11 and err<4.e-7,(k,p,errs,err)
    return max(errs),err,agreement-target
def pgm(Z):
    k=Z.shape[1];M=np.hstack(subrows(Z))
    A,w,B=np.linalg.svd(M,full_matrices=False)
    H=(dagger(B)*w)@B
    P=A@B
    score=0.;miss=0.;s=0
    for i in range(k):
        q=[i,i+k];U=P[:,q];z=M[:,q]
        score+=norm(dagger(U)@z)**2
        s+=norm(H[np.ix_(q,q)])**2
        c=H[:,q].copy();c[q]=0.;miss+=norm(c)**2
    assert norm(P@H-M)<1.e-10 and np.linalg.eigvalsh(np.eye(len(Z)//2)-P@dagger(P)).min()>-1.e-10
    return max(abs(score-s),abs(norm(Z)**2-score-miss))
def main():
    rng=np.random.default_rng(68023)
    for mode in ('mixed_blocks','singletons'):
        out=[];pgr=[]
        for k in [2,3,4,5,6,8]:
            for it in range(12):
                p=k+it%3
                U=qr(rand(rng,(4*p,2*k),it%2))
                x=rng.uniform(.05,1,k)
                if it%2==0:x[1]=x[0]
                x/=norm(x);X=np.diag(x)
                Z=(U[:2*p,:k]+U[2*p:,k:])@X/2
                P=np.eye(k,dtype=complex)
                if it%2==0:P[:2,:2]=qr(rand(rng,(2,2),1))
                groups=np.array_split(P,k if mode=='singletons' else 2,axis=1)
                Pr=[g@dagger(g)for g in groups]
                F=np.vsplit(qr(rand(rng,(len(groups)*p,p),1)),len(groups))
                O=[unbiased(kron(b)@Z@a) if mode=='singletons' else qr(rand(rng,(2,2),1)) for a,b in zip(Pr,F)]
                out.append(apply(U,X,F,Pr,O,it<3));pgr.append(pgm(Z))
        A=np.array(out)
        if mode=='singletons':assert abs(A[:,2]).max()<1.e-11
        assert max(pgr)<1.e-11
        print('PASS',mode,len(out),'identity',max(A[:,0]),'auxiliary',max(A[:,1]),'square root',max(pgr),flush=True)
    k=p=3
    unit=np.eye(k)
    q=[np.array([1.,0]),np.array([1.,1])/np.sqrt(2),np.array([1.,1j])/np.sqrt(2)]
    W=np.stack([tensor(z,e)for z,e in zip(q,unit)],axis=1)
    J0=np.diag(np.exp(1j*np.array([.15,.28,.39])))
    U=np.block([[W@J0,W*0],[0*W,W@dagger(J0)]])
    F=[np.outer(e,e)for e in unit];X=np.diag([1.,2.,3.])/np.sqrt(14)
    K=(U[:2*p,:k]+U[2*p:,k:])/2;Z=K@X
    O=[unbiased(kron(b)@Z@a) for a,b in zip(F,F)]
    a,b,c=apply(U,X,F,F,O,True)
    sx=np.array([[0,1],[1,0]])
    sy=np.array([[0,-1j],[1j,0]])
    sz=np.diag([1,-1])
    M=np.array([(dagger(K)@tensor(s,np.eye(p))@K).diagonal().real for s in (sx,sy,sz)])
    assert abs(np.linalg.det(M))>.5 and abs(c)<1.e-12
    print('PASS three private flags with independent spin compressions, determinant',np.linalg.det(M),'checks',a,b,c,flush=True)
if __name__=='__main__':main()
