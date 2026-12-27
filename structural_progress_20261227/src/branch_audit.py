"""Check rectangular reduction, realification and Bell endpoint identities.
All tests compare physical columns rather than two versions of one expansion."""
from full_space import Full,swap_rows
from adversary import rand,qr,joint,S,G,norm
import numpy as np
from itertools import product
if not __debug__:raise RuntimeError('run without -O')
def block(A,B):
    # direct sum in the private register and the residual input register
    a,b=len(A)//4,len(B)//4
    C=np.zeros((4,a+b,2,2*(a+b)),dtype=np.result_type(A,B))
    C[:,:a,:,:2*a]=A.reshape(4,a,2,2*a)
    C[:,a:,:,2*a:]=B.reshape(4,b,2,2*b)
    return C.reshape(4*(a+b),4*(a+b))
def cross(X):
    a,b=X.shape
    M=np.zeros((a+b,a+b),X.dtype)
    M[:a,a:]=X;M[a:,:a]=X.T
    return M/np.sqrt(2)
def real(M):
    return np.stack((np.stack((M.real,-M.imag),axis=-1),np.stack((M.imag,M.real),axis=-1)),axis=1).reshape(2*len(M),2*M.shape[1])
def anti(M):
    return real(M)*np.tile([1,-1],M.shape[1])/np.sqrt(2)
def mk(A,B):return Full((A,swap_rows(len(A))@A,swap_rows(len(B))@B,B))
def loss(A,X):
    n=len(X);K=(A[:n,:n]+A[n:,n:])/2
    return 2*(norm(K@X)**2-norm(K@X@K.T)**2)
def diag(A,B,X):
    m,n=X.shape
    R0=A.conj().T@swap_rows(2*m)@A
    R1=B.conj().T@swap_rows(2*n)@B
    K=(A[:m,:m]+A[m:,m:])/2;L=(B[:n,:n]+B[n:,n:])/2
    r=sum(np.vdot(X,R0[i*m:i*m+m,j*m:j*m+m]@X@R1[i*n:i*n+n,j*n:j*n+n].conj()) for i,j in product(range(2),repeat=2))
    v=(norm(K@X)**2+norm(X@L.T)**2)/2
    return r,v
def main():
    rng=np.random.default_rng(3405636)
    n=0;mx=0.;cross0=0.;cnt=0
    for p,q,ic,j in product([1,2,3],[1,2,4],[1,0],range(4)):
        A=qr(rand(rng,(4*p,4*p),ic));B=qr(rand(rng,(4*q,4*q),ic))
        X=rand(rng,(2*p,2*q),ic);X/=norm(X)
        H=mk(A,B)
        D=block(A,B);Y=cross(X);J=mk(D,D)
        T=real(D);Z=anti(Y);G2=mk(T,T)
        u,v=diag(A,B,X)
        a=joint(D,Y,der=False);b=joint(T,Z,der=False)
        mx=max(mx,abs(u-a[1]),abs(v-a[2]),max(abs(x-y) for x,y in zip(a,b)),abs(loss(D,Y)-loss(T,Z)))
        for sign in (1,-1):
            e=H.metrics(X,sign*X)[0];h=J.metrics(Y,sign*Y)[0];l=G2.metrics(Z,sign*Z)[0]
            for k in ('r','v','f','Dpq','Dab','Wcol'):
                mx=max(mx,abs(e[k]-h[k]),abs(l[k]-e[k]))
            mx=max(mx,abs(e['r']-sign*u),abs(e['f']-(4*G*v+sign*u)))
            # Direct maximization over the two endpoint columns as a dense Schur step.
            N=4*p*q
            hp,hq=H.lift(2,X),H.lift(3,sign*X)
            B0=np.block([[S*np.eye(N),-np.eye(N)],[-np.eye(N),S*np.eye(N)]])
            d=np.concatenate([4*H.restrict(k,hp+hq).ravel() for k in range(2)])
            z=np.linalg.solve(B0,d)
            w=float(np.vdot(d,z).real/2)+sign*u.real
            mx=max(mx,abs(w-(e['f']-e['Dpq']-e['Dab'])))
            if sign<0:assert e['f']<5.18908732
            cnt+=1
        # Off-block inner products after taking sum and difference.
        Q=rand(rng,X.shape,ic);Q/=norm(Q)
        h=H.lift(2,X)+H.lift(3,X);k=H.lift(2,Q)-H.lift(3,Q)
        z0=[H.restrict(t,h) for t in range(2)];z1=[H.restrict(t,k) for t in range(2)]
        cross0=max(cross0,abs(np.vdot(h,k)),*(abs(np.vdot(a,b)) for a in z0 for b in z1))
        n+=1
    assert max(mx,cross0)<1e-11
    print('PASS independent rectangular pairs',n,'both branches',cnt,'max identities',mx,'max off diagonal',cross0,flush=True)
if __name__=='__main__':main()

