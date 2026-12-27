"""Find exact equality columns for the projective transmission dual.
Construction only. The verifier will check all matrices in original coordinates.
Each contact is z[0]+k*z[1], k=2/s, with integer entries."""
from itertools import product,permutations
from functools import reduce
import numpy as np
import scipy.linalg as la
import sys
from spin_relax import W,R,F,b,kill,p,shape,V,S,G
from pathlib import Path
WI,RI,FI=[np.rint(q).astype(np.int64) for q in [W,R,F]]
p0=(2*p).astype(np.int64)
V0=V.reshape(4,-1).astype(np.int64)
b0=b.astype(np.int64)
P2=b0.reshape(8,8)
J=np.eye(8,dtype=np.int64)*2-P2
PH2=np.kron(P2,np.eye(8,dtype=np.int64))
u=(2/S)
f_v=(np.outer(p,b)+np.outer(b,p))/2
f_r=sum(np.outer(V[i,j],V[j,i]) for i in range(2) for j in range(2))
def constraints():
    l0=np.array([L@Z.reshape(8,8).astype(int)@Q for Z in kill for L in (P2,J) for Q in (P2,J)],np.int64).reshape(-1,64)
    return [l0,np.vstack([l0,p0])]
N0=constraints()
# Positive signs in Y+X+t U annihilate B-t A F columns.
def candidates():
    perm=[0,5,1,3,4,2,6,7]
    A=np.eye(8,dtype=int)[:,np.array(perm)[[0,1,3,4,5,7]]]
    C=A.reshape(4,2,2,3).transpose(2,0,1,3)[::-1].copy()
    C[1]*=-1;C=C.reshape(8,2,3)
    basis=np.stack([np.array([1,0,1]),np.array([0,1,0])])
    names=['P','Q','L','Upp','Upm','Ump','Umm','Kp','Km']
    out={k:[] for k in names}
    def put(tag,z):
        d=32 if tag=='L' else 64
        z=z.reshape(2,d,-1)
        for t in (z.real,z.imag):
            assert np.max(abs(t-np.rint(t)))==0
            m=t.astype(np.int64)
            for r in m.transpose(2,0,1):
                v=np.gcd.reduce(r.ravel())
                if v:out[tag].append(r//v)
    groups=[(1,0,0,0),(1,1,0,0),(1,0,1,0),(1,0,0,1),(1,1,1,0),(1,1,0,1),(1,0,1,1),(2,1,1,1),(1,2,1,1),(1,1,2,1),(1,1,1,2),(2,1,0,1)]
    for a,h,c,d in groups:
        Y=np.array([[a+1j*h,c+1j*d],[-c+1j*d,a-1j*h]])
        v=np.kron(Y,Y);t=np.kron(Y,v)
        U=np.einsum('ab,bpj->apj',t,C)
        for key,H in [('P',U.conj()),('Q',U)]:
            put(key,np.einsum('apj,crj,sj->sacpr',U,H,basis))
        unused=[(0,1),(3,0)]
        for i,j in unused:
            z=np.einsum('u,aj->uaj',v[:,i],U[:,j].conj())
            put('L',np.stack([z,z*0]))
        E=np.einsum('apj,bpl->abjl',U.conj(),U).reshape(64,3,3)
        for tag,Y0 in [('p',E.real),('m',E.imag)]:
            put('K'+tag,np.stack([Y0,Y0*0]))
            A0=np.einsum('ajl,sl->sajl',Y0,basis)
            B0=np.einsum('ab,bjl,sj->sajl',FI,Y0,basis)
            put('U'+tag+'p',A0-B0)
            put('U'+tag+'m',A0+B0)
    for name,a in out.items():
        m=np.array(a,dtype=np.int64)
        A=m[:,0]+u*m[:,1]
        nz=np.linalg.norm(A,axis=1)>1e-10
        A=A[nz];m=m[nz];A/=np.linalg.norm(A,axis=1)[:,None]
        _,q,j=la.qr(A.T,mode='economic',pivoting=True)
        r=int(np.sum(abs(np.diag(q))>1e-8))
        out[name]=m[j[:r]].transpose(1,2,0)
    return out
def rawslack(P,Q,L,U,X,s=S,g=G,em=0.):
    M={'P':P,'Q':Q,'L':L}
    ell=L.reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
    Y=np.kron(np.eye(2),L)+X
    for j,sig in enumerate([1,-1]):
        G0=U[j]
        name='p' if sig>0 else 'm'
        M['U'+name+'p']=Y+G0;M['U'+name+'m']=Y-G0
        a=s*np.outer(p,p)-(g+em/2)*f_v-sig*(f_r-em*np.outer(b,b)/8)
        a-=shape(P+sig*Q)+(np.outer(p,ell)+np.outer(ell,p))/2
        a+=G0@F
        a=(a+a.T)/2
        M['K'+name]=(a+F@a@F)/2
    return M
def restrict(k):
    if k in ('P','Q','L'):return np.eye(32 if k=='L' else 64)
    return la.null_space(N0[int(k[1]=='m')],rcond=1.e-10)
def diagnostic(f,Z=None,verbose=True):
    if Z is None:Z=candidates()
    data=np.load(f)
    M=rawslack(*[data[t] for t in ('P','Q','L','U','X')],s=data['T'],em=data['em'])
    print('test',f,'T-s',data['T']-S,'m0 coeff',data['em'],flush=True)
    for key,V1 in M.items():
        N=restrict(key);z=Z[key][0]+u*Z[key][1]
        assert np.linalg.norm(z-N@(N.T@z))<1.e-8
        z0=la.orth(z);assert z0.shape[1]==z.shape[1]
        a=N.T@V1@N;w=np.linalg.eigvalsh(a)
        rank0=len(z0.T)
        space=la.null_space(z0.T@N,rcond=1.e-10)
        loss=np.linalg.norm(N.T@V1@z0)
        ev=np.linalg.eigvalsh(space.T@a@space)
        print(key,'size',len(w),'expected zero',rank0,'num',sum(w<1e-5),'min %.2g'%w.min(),'res %.2g'%loss,'other',ev[:4].round(9),flush=True)
    PH=PH2/2
    X=data['X']
    print('cross',np.linalg.norm(X-PH@X-X@PH+2*PH@X@PH),flush=True)
if __name__=='__main__':
    z=candidates()
    for f in sys.argv[1:]:diagnostic(f,z)

