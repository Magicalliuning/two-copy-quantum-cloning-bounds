"""Physical checks for the nearest balanced transfer and its auxiliary control.
This is a numerical index check. The proof is in SPIN_TRANSFER.md.
"""
import numpy as np
from transfer_check import J,root,fid,pair_test
from reduced import sing,kron,phi
from adversary import norm,qr,rand,S,G,joint
if not __debug__:raise RuntimeError('run without -O')
def dagger(A):return A.conj().T
def gram(A):return dagger(A)@A
def trace_product(A,B):return np.real(np.vdot(A,B))
def spin(A):return np.kron(A,np.eye(2))
def sample(A,x,O,aux=False):
    k=len(x);p=A.shape[0]//4
    X=np.diag(x);D=kron(X)
    P=sing(A);H=D@P@D
    f,r,v=joint(A,X,der=False)
    R=np.eye(2*k)-2*P
    h=norm(root(D)@(P-J(P))@root(D))**2/2
    Z=(A[:2*p,:k]+A[2*p:,k:])@X/2
    rot=np.kron(O,np.eye(p))
    B,C=np.split(rot@Z,2)
    L,vals,W=np.linalg.svd(C@dagger(B))
    V=L@W;M=(B+dagger(V)@C)/2
    U=dagger(rot)@np.vstack([M,V@M])
    dist=norm(Z-U)**2
    g=(v-2*vals.sum())/2
    E=dagger(O)@np.diag([1,-1])@O
    S0=np.kron(E,np.eye(k))
    Y0,Y1=np.vsplit(U,2)
    T=gram(np.hstack([Y1,-Y0]))/2
    X0=S0@T@S0
    Q=S0@P@S0
    err=[abs(v-norm(Z)**2),abs(dist-g),abs(v-dist-norm(U)**2),
         abs(trace_product(Z,U)-norm(U)**2),norm(dagger(U)@np.kron(E,np.eye(p))@U),
         norm(phi(T)-T-2*X0),norm(T+X0-kron(gram(U))/2),
         abs(norm(root(D)@R@root(D))**2-r-4*h)]
    sharp=f+4*h-4*G*dist
    assert sharp<S+2.e-10 and max(err)<4.e-11
    diff=0.
    if aux:
        L1=fid(H,T)+fid(D@D-H,T+2*X0)-2*np.trace(T).real
        r0,L0,v0=pair_test(P,Q,T,X0,D)
        diff=max(abs(L0-L1),abs(r0-r-4*h),norm(U)**2-L1,L1-v0,0.)
        assert diff<3.e-7
    return max(err),dist,sharp,diff,v
def balanced(k,p,O,rng,one=False):
    V=qr(rand(rng,(p,k),1));L=qr(rand(rng,(p,p),1))
    W=np.kron(dagger(O),np.eye(p))@np.vstack([V,L@V])/np.sqrt(2.)
    Q=qr(rand(rng,(k,k),1));a=rng.uniform(.03,1.35,k)
    if one:a[1:]=np.pi/2
    U=(Q*np.exp(1j*a))@dagger(Q)
    Z0=W@U;Z1=W@dagger(U)
    return np.block([[Z0,0*Z0],[0*Z1,Z1]])
def main():
    rng=np.random.default_rng(1272007)
    n=0
    for mode in ('generic','balanced','rank1'):
        out=[]
        for k in [1,2,3,4,5,6,7,8]:
            for i in range(12):
                p=k+i%3;x=rng.uniform(.02,1,k);x/=norm(x)
                O=qr(rand(rng,(2,2),1))
                A=qr(rand(rng,(4*p,2*k),i%2)) if mode=='generic' else balanced(k,p,O,rng,mode=='rank1')
                assert norm(gram(A)-np.eye(2*k))<1.e-10
                out.append(sample(A,x,O,i<3));n+=int(i<3)
        y=np.array(out)
        if mode!='generic':assert max(y[:,1])<1.e-22
        print('PASS',mode,'samples',len(out),'maximum [identity error,distance,adjusted f,pair residual,v]',y.max(axis=0).tolist(),flush=True)
    print('PASS explicit auxiliary pairs',n,flush=True)
if __name__=='__main__':main()
