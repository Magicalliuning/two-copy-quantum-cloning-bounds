"""Test constructive equal-mean, orthogonal directions on physical gates."""
import numpy as np
from dense_checks import family
from adversary import norm,rand,qr,joint,S
from reduced import ptr,sing
if not __debug__:raise RuntimeError('assertions required')
def adj(a):return a.conj().T
def ex(A,u):return np.vdot(u,A@u).real
def inputs(A,x):
    k=len(x);m=len(A)//2
    K=(A[:m,:k]+A[m:,k:])/2
    E=adj(K)@K
    G=ptr(sing(A))
    return E,G
def pick(L,M,N,sign):
    # L L* is a possibly unnormalized state, with full column rank L.
    L=L/norm(L)
    c=np.vdot(L,N@L).real
    w,V=np.linalg.eigh(adj(L)@(N@L-c*L))
    F=np.fft.fft(np.eye(len(w)),norm='ortho')
    R=L@V@F
    W=R/np.linalg.norm(R,axis=0)
    vals=np.diag(adj(W)@M@W).real
    i=int(np.argmax(sign*vals))
    assert sign*(vals[i]-np.vdot(L,M@L).real)>-1.e-11
    return W[:,i]
def extract(Cov,x,M,N,n):
    k=len(x)
    m=np.sum(x*x*np.diag(M)).real;t=np.sum(x*x*np.diag(N)).real
    A=M-m*np.eye(k);B=N-t*np.eye(k)
    p=np.trace((A*x)@(B*x)).real/np.trace((B*x)@(B*x)).real
    R=A-p*B;Y=R*x[:,None]*x[None,:]
    d=np.trace(R@Y).real
    w,U=np.linalg.eigh(Y)
    result=[]
    for s in [1,-1]:
        mask=w*s>1.e-14
        L=U[:,mask]*np.sqrt(w[mask]*s)
        result.append(pick(L,M,N,s))
    u,v=result
    gap=ex(M,u)-ex(M,v)
    residual=max(abs(np.vdot(u,v)),abs(ex(N,u)-ex(N,v)),abs(np.trace(Y)),abs(np.trace(Y@N)),
        abs(d-np.trace(Y@M)),max(0.,sum(abs(w))**2-d),max(0.,2*np.sqrt(d)-gap),
        abs(d-1/(n@np.linalg.inv(Cov)@n)))
    assert residual<3.e-10 and gap>0 and abs(norm(u)-1)<1.e-10 and abs(norm(v)-1)<1.e-10
    return residual,gap
def check(A,x,edge):
    E,G=inputs(A,x)
    k=len(x);X=np.diag(x);M=[z-np.sum(x*x*np.diag(z)).real*np.eye(k) for z in (E,G)]
    W=np.array([[np.trace((a*x)@(b*x)).real for b in M]for a in M])
    lam=np.linalg.eigvalsh(W)[0]
    e=[];gap=[]
    for t in np.arange(12)*np.pi/12:
        n=np.array([np.cos(t),np.sin(t)])
        r,d=extract(W,x,n[0]*E+n[1]*G,n[0]*G-n[1]*E,n)
        e.append(r);gap.append(d)
    if edge:
        assert abs(joint(A,X,der=False)[0]-S)<1.e-10
        assert lam>1/400 and min(gap)>.1
    return lam,min(gap),max(e)
def main():
    rng=np.random.default_rng(122739)
    for exact in [False,True]:
        rows=[]
        for p in [2,3,4,6,8,10,12]:
            for ic in [0,1]:
                for j in range(4):
                    if exact:
                        A,X,_=family(rng,p,[p//2] if j%2 else [1]*(p//2),ic)
                        h=np.flatnonzero(X.diagonal());x=X.diagonal()[h]
                        A=A[:,np.r_[h,h+2*p]]
                    else:
                        k=2*p-(j%2)
                        A=qr(rand(rng,(4*p,2*k),ic))
                        x=rng.uniform(.04,1,k);x/=norm(x)
                    rows.append(check(A,x,exact))
        y=np.array(rows)
        print('PASS',('cubic' if exact else 'random'),len(rows),'pairs',12*len(rows),'min eigen',y[:,0].min(),'min gap',y[:,1].min(),'max residual',y[:,2].max(),flush=True)
if __name__=='__main__':main()
