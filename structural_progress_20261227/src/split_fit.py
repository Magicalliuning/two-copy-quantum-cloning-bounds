"""Fit affine equality constraints from physical columns in a rational basis.
Exact checks use an independent file reader and do not need this solver."""
from split_basis import *
from scipy import sparse
import clarabel as cb
from fractions import Fraction
keys=['P','Q','L','U','X']
def read():
    f=Path('tmp/split_basis.npz')
    if not f.exists():
        A=coords()
        np.savez(f,**dict(zip(keys,A)))
    d=np.load(f)
    return [d[k] for k in keys]
def twirl(M):
    A=(M+M.swapaxes(-1,-2))/2
    return (A+FI.astype(float)@A@FI.astype(float))/2
def base_affine(V0):
    # Scaled slacks 16 M: variables, 1,s,s²,eta
    P,Q,L,U,X=[np.pad(np.float64(mat),[(0,4)]+[(0,0)]*(mat.ndim-1)) for mat in V0]
    M={'P':P*8,'Q':Q*8,'L':L*8};n=len(L)
    ell=L.reshape(n,4,8,4,8).trace(axis1=1,axis2=3).reshape(n,-1)
    Y=X.copy()
    for i in (0,32):Y[:,i:i+32,i:i+32]+=L
    for j,sig in enumerate([1,-1]):
        name='pm'[j];V=U[:,j]
        M['U'+name+'p']=(Y+V)*8;M['U'+name+'m']=(Y-V)*8
        A=-(P+sig*Q).reshape(n,8,8,8,8).swapaxes(2,3).reshape(n,64,64)
        A-=(ell[:,:,None]*p[None,None,:]+ell[:,None,:]*p[None,:,None])/2
        A+=V@FI.astype(float)
        A[-4]+=18/4*f_v-sig*f_r
        A[-3]+=np.outer(p,p)+f_v/4
        A[-2]-=f_v/4
        A[-1]+=-f_v/2+sig*np.outer(b,b)/8
        M['K'+name]=8*twirl(A)
    for name,H in M.items():
        H*=2
        assert np.max(abs(H-np.rint(H)))<1.e-9,name
        assert np.max(abs(H-H.transpose(0,2,1)))<1.e-9
    return M
def projector(name):
    if name in ('P','Q','L'):return np.eye(32 if name=='L' else 64)
    return proj(int(name[1]=='m')).astype(float)
def constraints_eq(M,Z):
    out=[]
    for name,H in M.items():
        N=projector(name)
        for c in Z[name]:
            assert abs(c).max()<10**7
        r=Z[name].shape[2]
        Y=[]
        for C in Z[name]:
            A=(N@(H@C)).reshape(len(H),-1).T
            Y.append(integer(A))
        D=np.stack(Y,axis=1)
        out.append(D[np.max(abs(D),axis=(1,2))!=0])
    A=np.vstack(out);V=A.reshape(len(A),-1)
    h=np.gcd.reduce(V,axis=1)[:,None,None]
    A//=h
    print('equations',A.shape,'height',abs(A).max(),flush=True)
    return A
def fixed(eta):return np.array([1,S,S*S,eta])
def wtblock(tag,B,N):
    # Use the central weight in an invariant real representation.
    if tag in ['P','L','Upp','Upm','Ump','Umm','Kp','Km']:
        n=N.shape[0];l=int(np.log2(n))
        label=lambda k: ((k//8).bit_count()-(k%8).bit_count())
        if tag in ['P','L']:
            ids=[k for k in range(n) if label(k)==(0 if n==64 else -1)]
        else:
            ids=[k for k in range(n) if abs(label(k))<=1]
    else:ids=[k for k in range(64) if k.bit_count()==3]
    D=np.eye(len(N))[:,ids]
    w=N.T@D
    W0=la.orth(w,rcond=1.e-8)
    w=W0@la.null_space(B.T@N@W0,rcond=1.e-8) if len(B.T) else W0
    return N@w
def reduced(M,Z,eq,e,verbose=True):
    S0=np.array([1,u])
    A=eq[:,0].astype(float)+u*eq[:,1]
    mat,rhs=A[:,:-4],-A[:,-4:]@fixed(e)
    sca=np.linalg.norm(mat,axis=1)
    mat/=np.maximum(sca,1.e-10)[:,None]
    rhs/=np.maximum(sca,1.e-10)
    w=np.concatenate([H[:-4].reshape(len(H)-4,-1) for name,H in M.items()],axis=1)
    R=la.cholesky(w@w.T)
    R=la.solve_triangular(R,np.eye(len(R)))
    L,h,V=la.svd(mat@R,full_matrices=False)
    rk=sum(h>1e-9)
    diff=np.linalg.norm(rhs-L[:,:rk]@(L[:,:rk].T@rhs))
    print('linear',rk,'free',len(R)-rk,'residual',diff,'sigma at rank',h[rk-2:rk+2],flush=True)
    assert diff<1e-6
    x0=R@(V[:rk].T@((L[:,:rk].T@rhs)/h[:rk]))
    B=R@V[rk:].T
    A0=np.zeros((len(B.T)+1,len(x0)+4));A0[0]=np.r_[x0,fixed(e)];A0[1:,:-4]=B.T
    blocks={};kernels={}
    for name,H in M.items():
        z=Z[name];d=z[0]+u*z[1]
        N=restrict(name)
        s=la.orth(d);assert s.shape[1]==z.shape[-1]
        V=wtblock(name,s,N)
        A0w=V.T@(H/16)@V
        mm=(A0@A0w.reshape(len(H),-1)).reshape(len(A0),len(V.T),-1)
        # Delete a common kernel that is exactly forced by the contact equations.
        W0=la.orth(np.hstack(mm),rcond=1e-8)
        shapes=(len(V.T),len(W0.T))
        if len(W0.T):blocks[name]=W0.T@mm@W0
        kernels[name]=N@la.null_space(s.T@N,rcond=1e-8)
        if verbose:print(name,'multiplicity',shapes,'kernel dimension',len(s.T),'common extra',shapes[0]-shapes[1],flush=True)
    return x0,B,blocks,kernels
def report(M,Z,kernels,x,e):
    for n,H in M.items():
        U=kernels[n]
        A=(np.r_[x,fixed(e)]@H.reshape(len(H),-1)).reshape(H.shape[1:])/16
        w=np.linalg.eigvalsh(U.T@A@U)
        print(n,'new zeros',sum(abs(w)<1e-7),'min',w.min(),'first',w[:11].round(8),flush=True)
def solve(V,M,Z,A,e,tag):
    x0,U,blocks,kernels=reduced(M,Z,A,e)
    n=len(U.T)
    v=[];cs=[]
    for name,T in blocks.items():
        d=T.shape[1]
        K=np.concatenate([T,-np.eye(d)[None]])
        i,j=np.tril_indices(d)
        K=K[:,i,j]*np.where(i==j,1.,np.sqrt(2))
        v.append(K.T)
        cs.append(cb.PSDTriangleConeT(d))
    D=np.vstack(v);D[abs(D)<1.e-12]=0.
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1e-9;ss.max_iter=150
    prob=cb.DefaultSolver(sparse.csc_matrix((n+1,n+1)),-np.eye(n+1)[n],-sparse.csc_matrix(D[:,1:]),D[:,0],cs,ss)
    sol=prob.solve();x=x0+U@sol.x[:n]
    print('projective margin',e,sol.status,sol.iterations,sol.x[-1],'height',abs(x).max(),flush=True)
    report(M,Z,kernels,x,e)
    np.savez('tmp/split_fit_'+tag+'.npz',x=x,eta=e,eq=A,**Z)
def main(args):
    cache=Path('tmp/split_contacts.npz')
    if not cache.exists():np.savez(cache,**extend(candidates()))
    Z=dict(np.load(cache));V=read()
    M=base_affine(V);A=constraints_eq(M,Z)
    for t in args:solve(V,M,Z,A,float(Fraction(t)),t.replace('/','_'))
if __name__=='__main__':main(sys.argv[1:])

