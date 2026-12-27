"""Cross-check Hermitian-part completion using the original physical rows."""
from completion_check import pauli,unpauli,R,s0,mix
from adversary import qr,rand,norm,S,G
import numpy as np
if not __debug__:raise RuntimeError('run without -O')
eta=89/500
def controlled(m,k,rng):
    Z=qr(rand(rng,(m,k),1));V=qr(rand(rng,(m,m),1))
    u=rng.normal(size=(m,4));u/=np.linalg.norm(u,axis=1)[:,None]
    p=np.array([1.,1j,1j,1j])
    return unpauli(np.einsum('ij,jb,b,jk->bik',V,u,p,Z))
def check(A,x):
    k=len(x);P=len(A)//4;I=np.eye(k);s=np.sqrt(x);J=np.diag(x)
    parts=pauli(A);K=parts[0];E=K.conj().T@K
    delta=K.conj().T@parts[1:]
    herm=(delta+delta.conj().transpose(0,2,1))/2
    w=lambda Z:norm(s[:,None]*Z*s[None,:])
    q=w(delta);u=w(herm);lam=27/20
    def product(M,scale):
        L,y,V=np.linalg.svd(s[:,None]*M*s[None,:],full_matrices=False)
        return np.sqrt(scale*y)[:,None]*L.conj().T/s[None,:],np.sqrt(y/scale)[:,None]*V/s[None,:]
    def bell(x):
        # Inputs (test, residual); outputs (first, second, private).
        Y=x.reshape(2,k,2*k)
        return np.einsum('ab,ijt->iabjt',np.eye(2)/np.sqrt(2),Y).reshape(2,2,2*k,2*k)
    blocks=[A.reshape(2,2,P,2*k)]
    C=0;D=0
    for i,j,l in [(1,2,3),(2,3,1),(3,1,2)]:
        B,V=product(delta[i-1],lam)
        F,H=product(herm[i-1],1.)
        # New private flag for every output.
        blocks.append(bell(np.kron(s0[0],B)-np.kron(s0[i],V)))
        blocks.append(bell(np.kron(s0[j],F)-1j*np.kron(s0[l],H)))
        C=C+B.conj().T@B
        D=D+V.conj().T@V+F.conj().T@F+H.conj().T@H
    assert u<=q+1.e-10 and w(C)<=np.sqrt(3)*lam*q+1.e-10
    assert w(D)<=np.sqrt(3)*(q/lam+2*u)+1.e-10
    T=np.concatenate(blocks,axis=2).reshape(-1,2*k)
    Z=C+D
    vals,V=np.linalg.eigh(I+Z);W=(V*np.sqrt(vals))@V.conj().T
    B=T@np.kron(np.eye(2),np.linalg.inv(W))
    X=W@J@W.T
    RR=R(A);Tex=pauli(T)
    def diff(A,B):return norm(A-B)/max(1.,norm(A),norm(B))
    err=[diff(T.conj().T@T,np.kron(np.eye(2),I+Z)),diff(R(T),RR+np.kron(np.eye(2),Z)/2),
        diff(Tex[0].conj().T@Tex[0],E+C),norm(Tex[0].conj().T@Tex[1:])/max(1.,norm(T)**2),
        diff(B.conj().T@B,np.eye(2*k))]
    r,v,m,_=mix(A,J);r1,v1,m1,_=mix(B,X)
    left=S-r-4*G*v-eta*m;right=S*norm(X)**2-r1-4*G*v1-eta*m1
    sing=I-(RR[:k,:k]+RR[k:,k:])/2
    d=4*G+2*eta
    N=2*(S-1)*I+2*sing-d*E
    NC=N-d*I+4*eta*E
    p=lambda H,J:np.trace((H*x)@(J.conj()*x)).real
    cost=p(NC,C)+p(N,D)+(S-.5-4*G)*p(C,C)+(2*S-1-d)*p(C,D)+(S-.5)*p(D,D)
    err.append(diff(left+cost,right))
    assert right>=-1.e-8 and min(np.linalg.eigvalsh(NC))>0 and min(np.linalg.eigvalsh(N))>0
    assert max(err)<2.e-10,err
    return err,q,u
def main():
    rng=np.random.default_rng(804735)
    for regime in ['generic','skew']:
        errs=[];qs=[];us=[]
        for k in [1,2,3,4,5,6,8,10]:
            for i in range(16):
                m=2*((k+1)//2+i%3);x=np.exp(rng.uniform(-4,1,k));x/=norm(x)
                U=controlled(m,k,rng) if regime=='skew' else qr(rand(rng,(2*m,2*k),i%2))
                err,q,u=check(U,x);errs.append(err);qs.append(q);us.append(u)
        if regime=='skew':assert max(us)<1.e-12 and max(qs)>.05
        print('PASS',regime,len(errs),'q max',max(qs),'Hermitian max',max(us),'max error',np.max(errs),flush=True)
if __name__=='__main__':main()
