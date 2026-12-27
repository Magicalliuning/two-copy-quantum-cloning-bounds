"""Physical pinching, simultaneous axes and harmonic-mean identities."""
from reduced import sing,restore,powers,kron,ptr,selfadj
from transfer_check import J,root
from adversary import qr,rand,joint,S,G,dot,norm
from dense_checks import family
import numpy as np
if not __debug__:raise RuntimeError("run without -O")
def adj(U):return U.conj().T
def gram(U):return adj(U)@U
def comm(A,B):return A@B-B@A
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def spinparts(P):
    k=len(P)//2
    return [ptr(np.kron(a,np.eye(k))@P) for a in pauli]
def val(R,D):return dot(R,D@R@D)
def cost(R,Q,Z,t):
    return dot(R-Z,Q@(R-Z))+dot(Z,Z@Q)/t
def optimum(R,Q,t):
    w,U=np.linalg.eigh(Q);T=adj(U)@R@U
    x=t*w[:,None];y=w[None,:]
    Z=U@(x/(x+y)*T)@adj(U)
    return Z,np.sum(abs(T)**2*w[:,None]*y/(x+y))
def test(A,x,parts,projective=False):
    k=len(x);n=len(A)//2
    f,r,v=joint(A,x,der=False)
    E=gram((A[:n,:k]+A[n:,k:])/2)
    P=sing(A);R=np.eye(2*k)-2*P;D=kron(x)
    W=x@x;B=sum(Pi@W@Pi for Pi in parts);Y=kron(root(B))
    Q=kron(W);qb=kron(B)
    H=spinparts(P);T=ptr(P)-np.eye(k)
    h=norm(root(D)@(P-J(P))@root(D))**2/2
    diff=val(R,Y)-val(R,D);coh=dot(E,W-B)
    errors=[norm(gram(A)-np.eye(2*k)),norm(sum(parts)-np.eye(k)),abs(val(R,D)-r-4*h),
        max(0.,-diff),max(0.,f+4*h+diff-4*G*coh-S),abs(v-dot(E,W)),
        abs(f+4*h+diff-4*G*coh-val(R,Y)-4*G*dot(E,B))]
    if projective:
        errors.extend([norm(P@P-P),norm(J(P)@J(P)-J(P)),norm(T@T+sum(a@a for a in H)-np.eye(k))])
        for a in H:
            errors.extend([norm(T@a+a@T)]+[norm(comm(a,b)) for b in H])
    for Pi in parts:
        errors.extend([norm(comm(kron(Pi),R)),norm(gram(Pi)-Pi)])
        rows=np.array([(Pi@a@Pi).reshape(-1) for a in H])
        sv=np.linalg.svd(rows,compute_uv=False)
        errors.append(norm(sv[1:]))
        Xi=kron(Pi)@Y
        errors.append(max(0.,val(R,Xi)+4*G*dot(E,Pi@W@Pi)-S*dot(Pi,W)))
    for t in (.125,1.,7.):
        Z,o=optimum(R,Q,t);U,a=optimum(R,qb,t)
        d=dot(U-Z,Q@(U-Z))+dot(U-Z,(U-Z)@Q)/t
        errors.extend([abs(cost(R,Q,U,t)-a),abs(cost(R,Q,Z,t)-o),abs(a-o-d)])
    assert max(errors)<1.e-10,(max(errors),f,v,r,h)
    return [max(errors),diff,coh,h,norm(W-B),norm(E-sum(y@E@y for y in parts)),f]
def random_control(rng,mode,k,j):
    # Distinct local axes. Random weighted input has generic off-sector terms.
    X=np.diag(rng.uniform(.09,1,k));X/=norm(X)
    h=j%2;Q=qr(rand(rng,(k,k),h))
    parts=[Q[:,:k//2],Q[:,k//2:]]
    p=2*k
    P=np.zeros((2*k,2*k),complex)
    AA=np.zeros((4*p,2*k),complex)
    a=0
    for V in parts:
        size=V.shape[1];b=a+2*size
        O=qr(rand(rng,(2,2),j%3!=0))
        P0=np.zeros((2*size,2*size),complex)
        for t in [0,1]:
            Z=qr(rand(rng,(size,size),h))
            d=rng.uniform(.01,.988,size)
            if mode!='contraction':d=np.array([float(i%2==t) for i in range(size)])
            P0+=np.kron(np.outer(O[:,t],O[:,t].conj()),(Z*d)@adj(Z))
        W=kron(V);P+=W@P0@adj(W)
        minus,plus=powers(P0)
        A=restore(qr(rand(rng,(2*size,2*size),h))@minus,qr(rand(rng,(6*size,2*size),h))@plus)
        AA.reshape(4,p,2*k)[:,a:b,:]=(A@adj(W)).reshape(4,b-a,2*k)
        a=b
    if mode!='flagged':
        minus,plus=powers(P)
        AA=restore(qr(rand(rng,(p,p),h))@minus,qr(rand(rng,(3*p,p),h))@plus)
    assert norm(P-sing(AA))<1e-10
    return AA,X,[V@adj(V) for V in parts]
def main():
    rng=np.random.default_rng(277093)
    for mode in ['flagged','unflagged','contraction']:
        z=np.array([test(*random_control(rng,mode,k,j),mode!='contraction') for k in [4,5,6,8,10,12] for j in range(12)])
        if mode=='flagged':assert max(abs(z[:,5]))<1e-10
        else:assert z[:,2].min()<-.001 and z[:,2].max()>.001
        assert z[:,1].min()>0 and z[:,4].min()>.001
        print('PASS',mode,len(z),'max error',max(z[:,0]),'min loss',min(z[:,1]),'cross range',min(z[:,2]),max(z[:,2]),'min state mixing',min(z[:,4]),'max effect mixing',max(z[:,5]),flush=True)
    out=[]
    for n in [2,3,4]:
        for a in range(8):
            A,x,_=family(rng,2*n,[1]*n,a%2);ii=np.r_[0:3*n]
            proj=[np.diag(np.isin(ii,[2*j,2*j+1,2*n+j]).astype(float)) for j in range(n)]
            A=A[:,np.r_[ii,ii+4*n]]
            out.append(test(A,x[:3*n,:3*n],proj,True))
    z=np.array(out);assert max(abs(z[:,-1]-S))<1e-10
    print('PASS cubic',len(z),'max error',max(z[:,0]),'max threshold discrepancy',max(abs(z[:,-1]-S)),flush=True)
    # Obstruction to simply dropping the partial-transpose penalty.
    f,r,v=joint(np.eye(4),np.eye(2)/np.sqrt(2.),der=False)
    P=sing(np.eye(4));h=norm(P-J(P))**2/4
    assert abs(f+4*h-(2+4*G))<1.e-12 and f<S<f+4*h
    print('PASS penalty control r,v,h',r,v,h,'f+4h',f+4*h,flush=True)
if __name__=='__main__':main()
