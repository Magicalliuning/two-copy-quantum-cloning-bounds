"""Random and structured sanity checks of the singlet dual identities.
No claim of proof from random matrices. Includes contractions on truncated Takagi support.
"""
import numpy as np
from numpy.linalg import norm
from reduced import kron,ptr,phi,sing,v_gate,factors
from adversary import qr,rand,joint,cubic,signed_swap_rows,S,G,dot
def j(A):
    k=len(A)//2
    return A.reshape(2,k,2,k).swapaxes(1,3).reshape(2*k,2*k)
def flip(A):
    k=len(A)//2
    Y=np.kron([[0.,1.],[-1.,0.]],np.eye(k))
    return Y@A.conj()@Y.T
def inspect(A,x):
    K=v_gate(A,np.eye(len(x)))
    P=sing(A);D=kron(np.diag(x));F=kron(np.diag(np.sqrt(x)))
    H=factors(K)[0];H=H.conj().T@H;C=D@H@D;N=F@H@F
    B=D@P@D;T=D@D;I=np.eye(len(D))
    f,r,v=joint(A,np.diag(x),der=False)
    z=dot(P,T)-dot(B,P)
    h=.5*norm(F@(P-j(P))@F)**2
    comm=norm(P@D-D@P)**2
    d=(2-r)/4
    eps=max(0,-np.linalg.eigvalsh(j(P))[0])
    sig=-dot(C,flip(j(P)))
    G0=np.kron(np.eye(2),K)
    R0=G0.conj().T@signed_swap_rows(G0)
    r0=dot(R0@D,j(R0@D))
    err=max(abs(z+h-d),abs(z-dot(T,P-P@P)-comm/2),abs(2*np.trace(C)-v),
            norm(phi(P)-P-2*flip(j(P))),norm(j(flip(P))-flip(j(P))),
            norm(F@flip(H)@F-flip(N)))
    assert err<2e-11
    assert min(z,h,d)>=-2e-12 and r0<=v+2e-11
    assert abs(r-r0)<=8*np.sqrt(max(0.,1-v))+1e-10
    assert dot(N,j(N))>=-.5*dot(N,N)-2e-11
    assert sig<=min(np.sqrt(max(0,.75*v*h)),eps*v/2)+1e-10
    assert f<=S-.015+3.3*comm-4*h+1.6*G*eps+1e-9
    for a in [1.09,1.2,1.294,1.32]:
        c=4-3*a;b=a-c
        Q=np.linalg.inv(c*I+b*P);W=np.linalg.inv(a*I-b*P)
        val=(dot(B,Q)+dot(T-B,W))/2
        diff=val-.5*dot(T,P@Q+(I-P)@W)
        assert v<=val+b*sig+1e-10
        assert val<=1/a+(1/c-1/a)*z+1e-10
        assert -1e-11<=diff<=(b/4)*(1/c**2+1/a**2)*comm+1e-10
        assert (1-3*a*b*c/16)*v<=1/a+(1/c-1/a)*d+1e-10
    return err,eps,f,r,v
def run():
    rng=np.random.default_rng(342045)
    total=0;nppt=0;worst=0
    for p in [2,3,4,6,8,12]:
        A0,X0=cubic(2*p)
        print('cubic',p,inspect(A0,X0.diagonal()))
        for t in range(60):
            n=4*p;k=int(rng.integers(1,2*p+1))
            U=rand(rng,(n,n),t%2)
            if t%4==0:U=np.eye(n)+U*1e-4
            if t%4==1:U=A0+U*1e-5
            x=rng.random(k)**3+.001;x=x/norm(x)
            A=qr(U)[:,np.r_[0:k,2*p:2*p+k]]
            err,e,*_=inspect(A,x)
            total+=1;nppt+=int(e>1e-8);worst=max(err,worst)
    print('PASS cases',total,'non-PPT',nppt,'worst identity error',worst)
if __name__=='__main__':run()
