"""Numerical stress checks for the frame and matched-amplitude proofs.
These tests do not use the scalar certificates as a substitute for a gate."""
from adversary import qr,rand,joint,norm,dot,signed_swap_rows,S,G
from dense_checks import family
import numpy as np
from itertools import product
k=2/S
b0=(1-k)/(2*np.sqrt(k))
def operator(A):
    r=A.shape[1]//2
    K=(A[:len(A)//2,:r]+A[len(A)//2:,r:])/2
    B=(A.conj().T@signed_swap_rows(A)).reshape(2,r,2,r)
    return K,B
def generate_frames(rng,r,ic,case):
    p=2*r
    H=qr(rand(rng,(3*p,p),ic)).reshape(3,p,p)
    T=qr(rand(rng,(p,p),ic))
    P=np.stack([H[0],H[1]/2**.5,H[1]/2**.5,H[2]]).reshape(-1,p)
    N=np.stack([np.zeros_like(T),T/2**.5,-T/2**.5,np.zeros_like(T)]).reshape(-1,p)
    A=np.zeros((p*4,2*r),dtype=N.dtype)
    bases=[qr(rand(rng,(2,2),ic)) for j in range(r)]
    order=list(rng.permutation(2*r));pairs=[]
    if r>=2 and case%4==0:
        order=[q for q in order if q>=4]
        pairs=[(0,2),(1,3)]
    while len(order)>=2 and (case%4==1 or rng.random()<.76):
        a=order[0]
        x=next((q for q in order if q//2!=a//2),None)
        if x is None:break
        order.remove(a);order.remove(x);pairs.append((a,x))
    pos=0;flags={}
    def setv(a,w,flag):
        nonlocal A
        ia,j=divmod(a,2)
        A[:,[ia,ia+r]]+=np.outer(w,bases[ia][:,j].conj())
        flags[a]=(flag,w)
    for a,d in pairs:
        for tag,ss,t in ((a,1,d),(d,-1,a)):
            ph=np.exp(1j*rng.uniform(0,6.28)) if ic else rng.choice([-1.,1.])
            setv(tag,ph*(P[:,pos]+ss*N[:,pos])/2**.5,t)
        pos+=1
    for a in order:
        choice=rng.integers(3)
        if choice==0:setv(a,P[:,pos],-1)
        if choice==1:setv(a,N[:,pos],-1)
        if choice==2:setv(a,(P[:,pos]+N[:,pos])/2**.5,-2)
        pos+=1
    return A,bases,flags
def framed(rng,r,ic,case):
    A,bases,flags=generate_frames(rng,r,ic,case)
    x=rng.uniform(.05,1,r);x/=norm(x)
    f,rr,v=joint(A,np.diag(x),der=False)
    K,B=operator(A);weights={};multi=0;phis=[];err=0
    frozen=0;loose=0
    err=max(err,norm(A.conj().T@A-np.eye(2*r)))
    for i in range(r):
        t=0
        for j in range(r):
            M=B[:,i,:,j];e=np.linalg.svd(M,compute_uv=False)
            err=max(err,np.max(abs(e-np.rint(e))))
            phis.append(x[i]*x[j]*np.trace(M@M).real)
            if i!=j and min(e)>.99:
                multi+=1;t=1
                assert norm(K[:,i])**2+norm(K[:,j])**2<=1.5+1e-12
        q=4*G*norm(K[:,i])**2
        for bit in range(2):
            a=2*i+bit
            flag,w=flags[a]
            if flag<0:
                if flag==-1:frozen+=1;q+=1
                else:loose+=1
            elif not t:
                U=bases[i][:,bit];w=w.reshape(2,2,-1)
                rho0=np.einsum('ijp,kjp->ik',w,w.conj());rho1=np.einsum('ijp,ikp->jk',w,w.conj())
                D=rho0-rho1
                dd=np.vdot(U,D@U).real
                ell2=np.trace(D@D).real/2
                weights[a]=(np.sqrt(1+b0*b0*ell2)-b0*dd)**2
                q+=weights[a]
        if not t:assert q<=S+1e-11
    for a,weight in weights.items():
        o=flags[a][0]
        u,v0=bases[a//2][:,a%2],bases[o//2][:,o%2]
        assert weight*weights[o]>=abs(np.vdot(u,v0))**4-1.e-11
    err=max(err,abs(sum(phis)-rr),abs(norm(K*x)**2-v))
    assert f<=S+1.e-11 and err<1.e-11
    return err,multi,len(weights),frozen,loose
def matched(rng,r,ic):
    p=2*r
    x=rng.uniform(.05,1,r);x/=norm(x)
    T0,T1,N0=np.split(qr(rand(rng,(3*r,r),ic))*np.sqrt(x),3)
    N1=qr(rand(rng,(r,r),ic))@N0
    T=[np.vstack([T0,np.zeros_like(T0)]),np.vstack([np.zeros_like(T1),T1])]
    C=[np.vstack([N0,np.zeros_like(N0)]),np.vstack([np.zeros_like(N1),N1])]
    A=np.zeros((2,2,p,2,r),dtype=T0.dtype)
    for i in (0,1):
        A[i,i,:,i]=T[i];A[i,1-i,:,i]=T[1-i];A[1-i,i,:,i]=C[1-i]
    A=(A/np.sqrt(x)).reshape(4*p,2*r)
    K,B=operator(A);f,rr,v=joint(A,np.diag(x),der=False)
    N=N0.conj().T@N0
    D=[t.conj().T@t for t in T]
    J=[t.conj().T@c+c.conj().T@t for t,c in zip(T,C)]
    d=max(dot(*D),0);tt=[max(dot(w,N),0) for w in D]
    err=max(norm(A.conj().T@A-np.eye(2*r)),norm(B[0,:,1,:]),abs(v-dot(np.diag(x),sum(D))))
    for i in (0,1):
        err=max(err,norm(D[i]+J[1-i]-np.sqrt(x)[:,None]*B[i,:,i,:]*np.sqrt(x)))
    loss=k*sum((norm(w)-norm(N)/k)**2 for w in D)+2*(1+k)*d+(S+k-1)*sum(tt)-4*np.sqrt(d)*sum(np.sqrt(tt))
    m0=2*(v-norm((K*x)@K.T)**2)
    assert -1.e-11<loss<=S-f+1.e-11 and m0>0 and err<1e-11
    return err,S-f-loss,m0
if __name__=='__main__':
    rng=np.random.default_rng(20261803)
    cfg=list(product(range(1,9),(0,1),range(24)))
    h=np.array([framed(rng,*a) for a in cfg])
    m=np.array([matched(rng,r,ic) for r,ic,_ in cfg])
    print('frames',len(h),'max error',max(h[:,0]),'full, single, fixed, unmatched directed counts',h[:,1:].sum(axis=0))
    print('matched',len(m),'max error',max(m[:,0]),'min extra slack',min(m[:,1]),'min m0',min(m[:,2]))
    print('PASS partial-isometry frames and matched-amplitude identities')

