"""Eliminate the gate at fixed compression P. Real/complex, rectangular active subspace.
All arithmetic here is for exploration. See exact_lift_bound.py for a rational upper test.
"""
from pathlib import Path
import numpy as np, json,sys,time
from numpy.linalg import norm
from full_space import Full,swap_rows,S,G
from adversary import rand,qr,normalized,complete,optimize,joint,dot
def kron(M):return np.kron(np.eye(2),M)
def ptr(M):
    k=len(M)//2
    return M[:k,:k]+M[k:,k:]
def phi(M):return 2*kron(ptr(M))-M
def sing(A):
    p=len(A)//4
    t=(A[p:2*p]-A[2*p:3*p])/np.sqrt(2)
    return t.conj().T@t
def selfadj(A):return (A+A.conj().T)*.5
def powers(P):
    e,Q=np.linalg.eigh(selfadj(P))
    assert e.min()>-1e-9 and e.max()<1+1e-9
    e=np.where(e<1e-13,0.,np.where(e>1-1e-13,1.,e))
    return [(Q*np.sqrt(d))@Q.conj().T for d in (e,1-e)]
def factors(Z):
    a,b=np.split(Z,2,axis=0);O=np.zeros_like(a)
    return np.hstack([b,-a])/np.sqrt(2),np.block([[a,O],[b/np.sqrt(2),a/np.sqrt(2)],[O,b]])
def restore(neg,pos):
    a,b,d=np.split(pos,3,axis=0)
    return np.vstack([a,(b+neg)/np.sqrt(2),(b-neg)/np.sqrt(2),d])
def v_gate(A,X):
    m=len(A)//2;k=len(X)
    return .5*(A[:m,:k]+A[m:,k:])@X
def maximize_v(P,X,rng,rounds=80,tol=1e-12,Z=None,log=False):
    k=len(X);p=2*k
    if Z is None:Z=qr(rand(rng,(2*p,k),np.iscomplexobj(P) or np.iscomplexobj(X)))@X
    D=kron(X)
    U,V=powers(P)
    old=-1.
    for it in range(rounds):
        F=0.;Q=[]
        for h,w in zip((U,V),factors(Z)):
            L,d,R=np.linalg.svd(w@D.conj().T@h,full_matrices=False)
            F+=sum(d)
            Q.append((L@R)@h)
        A=restore(*Q)
        new=v_gate(A,X)
        v=dot(new,new)
        assert v>=old-1e-10
        assert abs(v-(F-dot(Z,Z)+norm(new-Z)**2))<1e-9
        if v-old<tol: break
        old=v;Z=new
    assert norm(sing(A)-P)<2e-9 and norm(A.conj().T@A-np.eye(2*k))<1e-10
    if log:print('iterations',it+1,'v',v,'U mismatch',norm(A.conj().T@A-np.eye(2*k)),'P error',norm(sing(A)-P))
    return A,v
def input_signed():
    z=json.loads(Path('checks/signed_input.json').read_text())
    X=normalized(np.array(z['X_int'])/z['X_denom'])
    Gs=np.array(z['G_int'])/z['G_denom']
    A=np.linalg.solve(np.eye(len(Gs))-Gs,np.eye(len(Gs))+Gs)
    P=(np.eye(8)-A.T@swap_rows(8,1)@A)/2
    return A,P,X
def reduced_r(P,X):
    n=len(P);k=len(X);R=np.eye(n)-2*P;RD=R@kron(X)
    J=RD.reshape(2,k,2,k).swapaxes(1,3).reshape(n,n)
    return dot(RD,J)
def tests():
    rng=np.random.default_rng(381)
    maxerr=0
    for ic in (0,1):
        for k in range(1,7):
            for t in range(3):
                A=qr(rand(rng,(8*k,2*k),ic))
                x=np.diag(rng.random(k)+.05);x=x/norm(x)
                T=kron(x);P=sing(A)
                B=T@P@T
                J=B.reshape(2,k,2,k).swapaxes(1,3).reshape(2*k,2*k)
                r=2-4*np.trace(B).real+4*dot(P,J)
                f0,r0,v0=joint(A,x,der=False)
                U,v=maximize_v(P,x,rng,rounds=8,Z=v_gate(A,x));f1,r1,v1=joint(U,x,der=False)
                assert v1>=v0-1e-11
                C=v_gate(U,x);D,E=factors(C);Z=D.conj().T@D
                maxerr=max(maxerr,abs(r-r0),abs(r-r1),abs(v-v1),norm(Z.conj().T-Z),norm(phi(Z)-E.conj().T@E),abs(dot(C,C)-2*np.trace(Z)))
    print('36 positive contraction cases (real & complex), max error',maxerr,flush=True)
    assert maxerr<2e-10
    Ad,Pd,Xd=input_signed()
    for name,P in [('original',Pd),('opposite',np.eye(8)-Pd)]:
        B,v=maximize_v(P,Xd,rng,rounds=1200,tol=2e-15,log=True)
        f,r,_=joint(B,Xd,der=False)
        C,X=complete(B,Xd)
        np.savez('checks/lift_'+name+'.npz',A=C,X=X,f=f)
        print('unsigned lift',name,'f',f,'r',r,'v',v,'required to beat s',(S-r)/(4*G),flush=True)
        assert abs(r-reduced_r(Pd,Xd))<1e-11
if __name__=='__main__':tests()
