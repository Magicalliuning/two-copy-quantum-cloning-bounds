"""Numerical physical test of high/error orthogonal completion. The
underlying inequality is derived symbolically in COMPLETION.md."""
import numpy as np,sys
from adversary import qr,rand,norm,cubic,joint,S,G
from itertools import product
from split_audit import audit,arrays,physical
if not __debug__:raise RuntimeError('run without -O')
s0=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def pauli(U):
    return np.einsum('jai,abik->jbk',s0.conj(),U.reshape(2,len(U)//2,2,-1))/2
def unpauli(P):return np.einsum('jai,jbk->abik',s0,P).reshape(2*P.shape[1],-1)
def R(U):
    return U.conj().T@U.reshape(2,2,-1,U.shape[1]).swapaxes(0,1).reshape(U.shape)
def mix(A,X):
    k=len(X)
    W=pauli(A);K=W[0];E=K.conj().T@K
    v=norm(K@X)**2;m=2*(v-norm(K@X@K.T)**2)
    B=R(A).reshape(2,k,2,k)
    r=sum(np.vdot(X,B[i,:,j]@X@B[i,:,j].conj()).real for i,j in product(range(2),repeat=2))
    return np.array([r,v,m,r+4*G*v+m/6])
def orthogonalize(A,x,lam=1.):
    k=len(x);p=len(A)//4
    W=pauli(A);K=W[0]
    assert norm(A-unpauli(W))<1.e-11
    delta=K.conj().T@W[1:]
    e=K.conj().T@K
    T=np.sqrt(x);R0=R(A)
    g=np.eye(k)-(R0[:k,:k]+R0[k:,k:])/2
    gaps=delta*T[:,None]*T[None,:];q=norm(gaps)
    H=np.zeros((k,k),complex);Z=H.copy();F=np.zeros((4,6,k,k),complex)
    for i,b in enumerate(gaps):
        V,s,W1=np.linalg.svd(b,full_matrices=False)
        C=np.sqrt(s*lam)[:,None]*V.conj().T/T[None,:]
        D=np.sqrt(s/lam)[:,None]*W1/T[None,:]
        j,a,r=1+i,1+(i+1)%3,1+(i+2)%3
        F[0,2*i]=F[a,2*i+1]=C
        F[j,2*i]=-D;F[r,2*i+1]=-1j*D
        Z+=C.conj().T@C
        H+=2*(C.conj().T@C+D.conj().T@D)
    # Separate auxiliary flags for the six sets of rows. Each has a Bell pair.
    V=np.einsum('ab,jtpk->jatbpk',np.eye(2)/np.sqrt(2),F).reshape(4,2,-1,k)
    V=np.concatenate([W.reshape(4,2,p,k),V],axis=2).reshape(4,-1,k)
    D=unpauli(V)
    def err(A,B=0):return norm(A-B)/max(1.,norm(A),norm(B))
    Y=np.eye(k)+H
    w,U=np.linalg.eigh(Y);z=(U*np.sqrt(w))@U.conj().T
    B=D@np.kron(np.eye(2),np.linalg.inv(z))
    X=z@np.diag(x)@z.T
    errors=[err(V[0].conj().T@V[1:]),err(D.conj().T@D,np.kron(np.eye(2),Y)),err(R(D),R0+np.kron(np.eye(2),H)/2),
            err(V[0].conj().T@V[0],e+Z),err(B.conj().T@B,np.eye(2*k))]
    t=lambda M,N:np.trace((M*x)@(N.conj()*x)).real
    r,v,m,a=mix(A,np.diag(x));f1=mix(B,X)
    tr=lambda M:np.trace(M*(x*x)).real
    vals=np.array([r+2*t(np.eye(k)-g,H)+t(H,H)/2,t(e+Z,Y),2*t(e+Z,Y-e-Z)])
    errors.extend([err(vals,f1[:3]),err(t(Y,Y),norm(X)**2)])
    h=norm(T[:,None]*H*T[None,:])
    assert h<=2*(lam+1/lam)*np.sqrt(3)*q+2.e-11
    assert f1[-1]<=S*t(Y,Y)+1.e-9 and f1[1]>=v-1.e-9 and f1[2]>=m-1.e-9
    z=(delta@delta.conj().transpose(0,2,1)).sum(axis=0)
    assert np.linalg.eigvalsh(e-e@e-z).min()>-1.e-10
    w0=tr(z);w1=norm(delta*x[None,:])**2
    assert q*q<=np.sqrt(max(0,w0*w1))+1.e-10 and w1<=1-v+1.e-10
    eta=1/6
    D0=H/2-Z
    M1=(4*(S-1)-4*G-2*eta)*np.eye(k)+4*g-8*G*e
    M2=4*(S-1)*np.eye(k)+4*g-(8*G+4*eta)*e
    err0=t(M1,Z)+t(M2,D0)+(4*S-2-8*G-2*eta)*t(Z,Z)+(8*S-4-8*G-4*eta)*t(Z,D0)+(4*S-2)*t(D0,D0)
    errors.append(abs((S-a+err0)-(S*norm(X)**2-f1[3]))/max(1.,abs(err0)))
    for c in (8*G,8*G+4*eta):
        P=4*g-c*e
        assert np.linalg.eigvalsh((8-c)*P+6*c*np.eye(k)-P@P).min()>-1.e-9
    if lam==1:assert err0<=79*q+177*q*q+1.e-9
    assert max(errors)<1.e-8,errors
    return [*errors,q,h,a-S,m]
def dilation(B,x):
    # Valid when K-adjoint annihilates all three errors.
    k=len(x);W=pauli(B);K=W[0]
    e=K.conj().T@K;V=B-np.kron(np.eye(2),K)
    w,U=np.linalg.eigh(e)
    J0=U[:,w>1.e-9];J1=U[:,w<1-1.e-9]
    s0=np.sqrt(w[w>1.e-9]);s1=np.sqrt(1-w[w<1-1.e-9])
    L=K@(J0/s0)
    T=V@np.kron(np.eye(2),J1/s1)
    A=np.concatenate((np.kron(np.eye(2),L).reshape(len(B),2,len(s0)),T.reshape(len(B),2,len(s1))),axis=2).reshape(len(B),-1)
    J=np.vstack([s0[:,None]*J0.conj().T,s1[:,None]*J1.conj().T])
    F=pauli(A)[0];r=F.conj().T@F
    after=J@np.diag(x)@J.T
    return max(norm(B-A@np.kron(np.eye(2),J)),norm(A.conj().T@A-np.eye(A.shape[1])),
               norm(r@r-r),norm(mix(A,after)-mix(B,np.diag(x))))
def main():
    rng=np.random.default_rng(914053);rows=[];d=[];fractional=0
    for ic in (0,1):
        for k in range(1,9):
            for j in range(8):
                p=(k+1)//2+j%3
                A=qr(rand(rng,(4*p,2*k),ic))
                x=np.exp(rng.uniform(-6,0,k));x/=norm(x)
                for lam in (1.,23/20):rows.append(orthogonalize(A,x,lam))
            for t in range(5):
                p=k+1;U=physical(p,2*p,p,ic,rng)
                v=qr(rand(rng,(2*p,k),ic));B=U@np.kron(np.eye(2),v)
                F=pauli(B)[0];E=F.conj().T@F
                fractional+=int(norm(E-E@E)>1.e-6)
                d.append(dilation(B,x))
                assert mix(B,np.diag(x))[-1]<=S+1.e-10
    y=np.array(rows);assert max(d)<1e-9
    print('PASS nonprojective compressed gates',len(d),'fractional',fractional,'maximum dilation error',max(d),flush=True)
    print('PASS unrestricted completion',len(y),'max errors',y[:,:8].max(axis=0),'q extremes',y[:,8].min(),y[:,8].max(),flush=True)
if __name__=='__main__':main()

