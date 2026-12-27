"""Independent tests of the dense m0=0 normal form and deficit identity."""
import numpy as np
from numpy.linalg import norm
from full_space import Full,swap_rows,S,G,W
from adversary import qr,rand,joint,normalized,dot
k=2/S
def fillout(p,cols):
    n=4*p
    m=n//2
    V=np.concatenate(cols,axis=1); a=V.shape[1]//2
    assert norm(V.conj().T@V-np.eye(2*a))<1e-10
    D=np.linalg.qr(V,mode='complete')[0][:,2*a:]
    return np.vstack([V[:,:a].T,D[:,:m-a].T,V[:,a:].T,D[:,m-a:].T]).T
def family(rng,p,groups,ic):
    # groups are disjoint singular subspaces of the low part.
    m=2*p;h=sum(groups);d=2*h
    assert p>=d
    priv=qr(rand(rng,(p,p),ic))
    Hi=np.zeros((4*p,2*d),dtype=priv.dtype)
    Lo=np.zeros((4*p,2*h),dtype=priv.dtype)
    yy=[];zz=[];idx=0;lidx=0
    for size in groups:
        lam=rng.uniform(.25,1.4)
        bs=qr(rand(rng,(2,2),ic))
        for b in [0,1]:
            q,t=bs[:,b],bs[:,1-b]
            Low=qr(rand(rng,(size,size),0))
            for j in range(size):
                ell=np.zeros(h);ell[lidx:lidx+size]=Low[:,j]
                u=np.kron(q,priv[:,idx])
                Hi[:,[idx,d+idx]]=np.kron(np.eye(2),u[:,None])
                Lo+=np.outer(np.kron(np.kron(q,t),priv[:,idx]),np.kron(t,ell).conj())
                yy.append(lam);idx+=1
        zz.extend([k*lam]*size);lidx+=size
    A=fillout(p,[Hi[:,:d],Lo[:,:h],Hi[:,d:],Lo[:,h:]])
    X=normalized(np.diag(yy+zz+[0.]*(m-d-h)))
    return A,X,d
def random_zero(rng,p,d,ic):
    m=2*p;C=qr(rand(rng,(m,m),ic))
    B=qr(rand(rng,(2,2),ic))
    # identity transmission on G, traceless unitary on its orthogonal complement
    A=np.kron(np.eye(2),C[:,:d]@np.eye(m)[:d])+np.kron(B@np.diag([1.,-1.])@B.conj().T,C[:,d:]@np.eye(m)[d:])
    X=np.diag(rng.uniform(.1,1.,size=m));X/=norm(X)
    return A,X,d
def verify(A,X,d,exact=False):
    m=len(X);p=m//2; n=2*m
    Qswap=swap_rows(n)
    K=(A[:m,:m]+A[m:,m:])/2
    M=A.conj().T@Qswap@A@np.kron(np.eye(2),X)
    B=M.reshape(2,m,2,m).transpose(0,2,1,3)
    J=lambda B:B.swapaxes(-1,-2)
    C,D,F,H=B[:,:,:d,:d],B[:,:,:d,d:],B[:,:,d:,:d],B[:,:,d:,d:]
    R=dot(B,J(B));v=norm(K@X)**2
    q=K@X@K.T
    m0=2*(v-norm(q)**2)
    Q=q.reshape(2,p,2,p).swapaxes(1,2)
    a=dot(C,J(C))
    pieces=np.array([(1-k)*(v-a),k*norm(C-J(C))**2/2,norm(D-k*J(F))**2/k,(1/k-1)*norm(H)**2,norm(H-J(H))**2/2])
    assert pieces.min()>-2e-12
    err=max(abs(m0),abs(v-a-norm(Q-Q.swapaxes(0,1))**2/2),abs(S-R-4*G*v-pieces.sum()))
    assert err<2e-11
    if exact:
        assert max(abs(S-R-4*G*v),norm(pieces),abs(v-2/(2+k*k)),abs(R-(2+4*k)/(2+k*k)))<2e-11
    return err
def samples():
    rng=np.random.default_rng(179329)
    errors=[];num=0
    for ic in (0,1):
        for p in (2,3,4,6,8,10,12):
            for t in range(4):
                errors.append(verify(*random_zero(rng,p,1+t%(2*p-1),ic)))
            for groups in [[p//2],[1]*(p//2)]:
                A,X,d=family(rng,p,groups,ic)
                errors.append(verify(A,X,d,True))
                # Scramble the residual basis by a dense potentially complex congruence.
                U=qr(rand(rng,(2*p,2*p),ic))
                B=A@np.kron(np.eye(2),U)
                Y=U.conj().T@X@U.conj()
                f,r,v,grad=joint(B,Y)
                assert abs(f-S)<2e-11 and norm(grad)<1e-10
                C=swap_rows(4*p)@B
                model=Full((B,C,C,B));met,col=model.metrics(Y,Y)
                assert max(met['Dpq'],met['Dab'],abs(met['Wcol']-W),abs(met['f']-S))<1e-10
                w=model.apply(col)
                eig_res=norm(w-W*col)/norm(col)
                assert eig_res<1e-10
                if num%2==0:
                    np.savez(f"checks/family_{ic}_{p}.npz",A=B,X=Y,f=f)
                print(f"ic={ic} p={p} groups={groups} rank={d*3//2} f-S={f-S:+.3g} v={v:.12f} Wcol={met['Wcol']:.15f} N={model.N} eigen_residual={eig_res:.4g} grad={norm(grad):.3g}",flush=True)
                num+=1
    print('matrix identities',len(errors),'maximum error',max(errors),'dense equality models',num)
if __name__=='__main__':samples()
