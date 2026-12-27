"""Physical Taylor model for the transition at two orthogonal Bloch axes."""
from pair_hess import make,rotation,S,G,k
import numpy as np
from scipy.linalg import qr,eigh
from numpy.linalg import norm
from itertools import product
from pathlib import Path
import json
U,_,X=make(rotation(np.pi/4),1.,np.zeros((8,8)),1)
swap=np.arange(16).reshape(2,2,4).swapaxes(0,1).ravel()
row=np.arange(16).reshape(4,4)[:,:2].ravel()
def basis(side):
    out=[]
    for n in [16,6]:
        g=(np.arange(n)//2%2 if n==16 else np.arange(n)//3)
        for i in range(n):
            for j in range(i+(n==16),n):
                if (g[i]!=g[j])!=side:continue
                A=np.zeros((16,16));Y=np.zeros((6,6))
                if n==16:
                    A[i,j]=1;A[j,i]=-1
                else:Y[i,j]=Y[j,i]=(np.sqrt(2) if side else 1.)
                out.append((A,Y))
    return tuple(map(np.array,zip(*out)))
def tr(A):return A.swapaxes(-2,-1)
def conj(A):return A.reshape(-1,2,6,2,6).swapaxes(2,4).reshape(-1,12,12)
def dot(A,B):return (A*B).sum(axis=(-2,-1))
def frob(A,B,d):return sum(dot(A[i],B[d-i]) for i in range(d+1))
def mult(A,B,d):return [sum(A[i]@B[j-i] for i in range(j+1) if i<len(A) and j-i<len(B)) for j in range(d+1)]
def jet(V,Y,W=None,Z=None,d=2):
    n=len(V)
    A=[np.broadcast_to(U,(n,16,12))]
    for j in range(1,d+1):A.append(V@A[-1]/j)
    T=[np.broadcast_to(X,(n,6,6)),Y]
    if d==4:
        A=[A[j]+(W@A[j-2] if j>=2 else 0)+(W@(W@A[0])/2 if j==4 else 0) for j in range(d+1)]
        T.append(Z)
    T.extend([np.zeros((n,6,6))]*(d+1-len(T)))
    K=[(m[:,:8,:6]+m[:,8:,6:])/2 for m in A]
    B=mult(K,T,d);C=mult(B,[tr(m) for m in K],d)
    R=mult([tr(m) for m in A],[m[:,swap,:] for m in A],d)
    D=[np.kron(np.eye(2),m) for m in T]
    H=mult(R,D,d)
    r=frob(H,[conj(h) for h in H],d)
    v=frob(B,B,d)
    return S*frob(T,T,d)-r-4*G*v,2*(v-frob(C,C,d))
def qmat(A,Y):
    M=jet(A,Y)
    i,j=np.triu_indices(len(A),1)
    Q=[np.diag(q) for q in M]
    for r in range(0,len(i),150):
        u=i[r:r+150];v=j[r:r+150]
        for R,f in zip(Q,jet(A[u]+A[v],Y[u]+Y[v])):
            R[u,v]=R[v,u]=(f-R[u,u]-R[v,v])/2
    return Q
def refined(u,F,M):
    R=F-u*M
    e=np.linalg.eigvalsh(R)
    print('root left eigen',e[:4],flush=True)
def probe():
    V,Y=basis(True)
    F,M=qmat(V,Y)
    I=qr(F,pivoting=True)[2][:56]
    q,m=(H[np.ix_(I,I)] for H in [F,M])
    assert np.linalg.eigvalsh(q).min()>1.e-5
    w,D=eigh(m,q);c=1/w[-1]
    print('F rank',np.linalg.matrix_rank(F,tol=1.e-8),'critical ratios',1/w[-5:],c,flush=True)
    H=q-c*m;j=np.argmax(abs(D[:,-1]));idx=np.r_[np.delete(I,j),I[j]]
    x=D[:,-1]/D[j,-1];x=np.r_[np.delete(x,j),1.]
    N=F-c*M
    assert norm(N[:,idx]@x)<1e-8
    K=N[np.ix_(idx[:-1],idx[:-1])]
    print('min principal',np.min(np.linalg.eigvalsh(K)),'max error',norm(N[:,idx]@x),'M',x@M[np.ix_(idx,idx)]@x,flush=True)
    A=np.einsum('i,ijk->jk',x,V[idx]);B=np.einsum('i,ijk->jk',x,Y[idx])
    W,Z=basis(False);F0,M0=qmat(W,Z);J=F0-c*M0
    def r4(w,z):
        v,y=jet(A[None],B[None],w,z,4)
        return v-c*y
    b0=r4(W[:1]*0,Z[:1]*0)[0]
    g=r4(W,Z)-b0-J.diagonal()
    h=np.linalg.lstsq(2*J,-g,rcond=1.e-8)[0]
    b1=b0+g@h+h@J@h
    print('diagonal rank',np.linalg.matrix_rank(J,tol=1.e-8),'res',norm(g+2*J@h),'initial quartic',b0,'minimum quartic',b1,flush=True)
    d=10**6
    h0=np.rint(h*d).astype(np.int64)
    A1=np.einsum('i,ijk->jk',h0/d,W)
    B1=np.einsum('i,ijk->jk',h0/d,Z)
    print('rounded F4',r4(A1[None],B1[None])[0],flush=True)
    for t in [.15,.05,.02,.01,.005]:
        from scipy.linalg import expm
        from adversary import joint
        U0=expm(t*t*A1)@expm(t*A)@U;X0=X+t*B+t*t*B1
        Y0=X0/norm(X0);K=(U0[:8,:6]+U0[8:,6:])/2
        f,_,v=joint(U0,Y0,der=False);m0=2*(v-norm(K@Y0@K.T)**2)
        print('t',t,'f',f,'m0',m0,'ratio',(S-f)/m0,'F4',(S-f-c*m0)*norm(X0)**2/t**4,flush=True)
    Path('checks/edge_directions.json').write_text(json.dumps(dict(idx=idx.tolist(),den=d,corr=h0.tolist()),indent=2)+'\n')
if __name__=='__main__':probe()

