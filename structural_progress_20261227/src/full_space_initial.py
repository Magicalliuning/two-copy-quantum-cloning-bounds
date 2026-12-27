"""Independent physical-space verifier. No C block-power kernels or cached scores.
Four full-space Bell isometries and their adjoints, with tested input first in each mixed gate.
A matrix-free product is on C^(4 nA nB), including all referee and private registers.
"""
import os, sys, glob, pathlib, json, time
import numpy as np
from numpy.linalg import norm
import scipy.linalg as sla
from scipy.sparse.linalg import LinearOperator, eigsh
S=5.19704249929008694225
G=4/(S-1); W=(4+S)/16

def swap_rows(n,neg=0):
    p=n//4
    return (np.eye(n).reshape(2,2,p,n).swapaxes(0,1) * np.where(np.arange(p)<neg,-1.,1.)[None,None,:,None]).reshape(n,n)

def symbasis(m):
    a,b=np.triu_indices(m);t=len(a)
    Q=np.zeros((m*m,t));d=np.arange(t)
    Q[m*a+b,d]=Q[m*b+a,d]=np.where(a==b,1.,1/np.sqrt(2))
    return Q
def solve_sym(A,neg=0,return_operator=False):
    m=A.shape[0]//2; K=(A[m:,m:]+A[:m,:m])/2; E=K.conj().T@K
    R=(A.conj().T@swap_rows(2*m,neg)@A).reshape(2,m,2,m).transpose(0,2,1,3).reshape(4,m,m)
    L=sum(np.kron(B,B.conj().T) for B in R)+2*G*(np.kron(E,np.eye(m))+np.kron(np.eye(m),E))
    Q=symbasis(m)
    L=Q.T@L@Q
    assert norm(L-L.conj().T)<1e-9
    if return_operator:return L,Q
    eig,U=sla.eigh(L,subset_by_index=[len(L)-1,len(L)-1])
    return eig[-1],(Q@U[:,-1]).reshape(m,m)
def read(path):
    p=pathlib.Path(path)
    if p.suffix=='.npz':
        z=np.load(p,allow_pickle=False)
        A,X=z['A'],z['X'];neg=int(z.get('neg',0))
        val=float(z['f'])
        if 'Up' in z:
            return tuple(z[k] for k in ('Up','Uq','Vp','Vq')),z['Xp'],z['Xq'],val
    elif '_gen_' in p.name:
        with p.open() as f:
            da,db,ic,nt,it,sd,raw=f.readline().split()
            da,db=int(da),int(db)
            arr=np.loadtxt(f)
        V=arr[:,0]+1j*arr[:,1]
        if not int(ic): assert norm(V.imag)==0; V=V.real
        out=[]; offset=0
        for a,b in [(4*da,4*da)]*2+[(4*db,4*db)]*2+[(2*da,2*db)]*2:
            out.append(V[offset:offset+a*b].reshape(a,b));offset+=a*b
        assert offset==len(V)
        return tuple(out[:4]),out[4],out[5],float(raw)
    else:
        with p.open() as f:
            mode,m,neg,sgn,tr,it,sd,val=f.readline().split()
            m,neg,val=int(m),int(neg),float(val)
            if int(mode):
                perm=np.fromstring(f.readline(),sep=' ',dtype=int)
                signs=np.fromstring(f.readline(),sep=' ')
                assert np.all(np.sort(perm)==np.arange(m*2)) and np.all(abs(signs)==1)
                A=np.eye(2*m)[:,perm]*signs
                top,X=solve_sym(A,neg)
                assert top>=val-1e-10
                # Discrete files have no saved X. The symmetric eigensolver recomputes it.
                val=top
            else:
                A=np.array([np.fromstring(f.readline(),sep=' ') for _ in range(2*m)])
                X=np.loadtxt(f)
    assert norm(X-X.T)<1e-9
    B=swap_rows(A.shape[0],neg)@A
    return (A,B,B,A),X,X,val

class Full:
    def __init__(self,Us):
        Up,Uq,Vp,Vq=Us
        self.dtype=np.result_type(*[u.dtype for u in Us])
        self.na,self.nb=len(Up),len(Vp);self.a,self.b=self.na//4,self.nb//4
        self.N=4*self.na*self.nb
        self.U=Us
        self.err=max(norm(u.conj().T@u-np.eye(len(u)),np.inf) for u in Us)
        assert self.err<1e-9
        self.mp=[(Up.reshape(self.na,2,self.na//2).transpose(1,0,2),Vp.reshape(self.nb,2,self.nb//2).transpose(1,0,2)),(Uq.reshape(self.na,2,self.na//2).transpose(1,0,2),Vq.reshape(self.nb,2,self.nb//2).transpose(1,0,2))]
    def lift(self,k,x):
        """k=0,1 endpoints, k=2,3 mixed. Endpoint free order (2 free bits,eA,eB)."""
        if k<2:
            Y=np.zeros((4,4,self.a,4,self.b),dtype=x.dtype)
            x=x.reshape(4,self.a,self.b)
            for j in range(4):
                if k==0:Y[j,j,:,:,:]=x.transpose(1,0,2)/2
                else:Y[j,:,:,j,:]=x/2
            return Y.reshape(2,2,self.na,self.nb)
        U,V=self.mp[k-2]
        Y=(U[:,None]@x.reshape(self.na//2,self.nb//2)@V.transpose(0,2,1)[None,:])/2
        return Y if k==2 else Y.swapaxes(0,1)
    def restrict(self,k,y):
        if k<2:
            z=y.reshape(4,4,self.a,4,self.b)
            if k==0: return sum(z[j,j].transpose(1,0,2) for j in range(4))/2
            return sum(z[j,:,:,j,:] for j in range(4))/2
        U,V=self.mp[k-2]
        y=y.reshape(2,2,self.na,self.nb)
        if k==3:y=y.swapaxes(0,1)
        return (U.conj().transpose(0,2,1)[:,None]@y@V.conj()[None,:]).sum(axis=(0,1))/2
    def apply(self,y):
        return sum(self.lift(k,self.restrict(k,y)) for k in range(4)).ravel()/4
    def metrics(self,xp,xq):
        hp,hq=self.lift(2,xp),self.lift(3,xq)
        p_err=max(norm(h-self.lift(k,self.restrict(k,h))) for k,h in [(2,hp),(3,hq)])
        assert p_err<1e-9
        n=(np.vdot(hp,hp).real+np.vdot(hq,hq).real)/2
        r=4*np.vdot(hp,hq).real/n
        F=np.array([[2*self.restrict(k,h) for h in [hp,hq]] for k in [0,1]])
        v=norm(F)**2/(4*n); f=r+4*G*v
        mismatch=G*norm(F[:,0]-F[:,1])**2/(2*n)
        z=F.sum(axis=1)
        endpoints=G*norm(z[0]-z[1])**2/(2*(S+1)*n)
        y=2*(S*z+z[::-1])/(S*S-1)
        col=hp+hq+self.lift(0,y[0])+self.lift(1,y[1])
        N=2*n+norm(y)**2
        wc=norm(col)**2/(4*N)
        bal=8*N/n*(wc-W)+mismatch+endpoints-(f-S)
        assert abs(bal)<2e-9,bal
        return dict(r=r,v=v,f=f,unit=self.err,Perr=p_err,Dpq=mismatch,Dab=endpoints,bal=bal,Wcol=wc),col.ravel()
    def power(self,col,seed=512,explicit=False):
        rng=np.random.default_rng(seed)
        z=rng.standard_normal(self.N)
        if self.dtype.kind=='c':z=z+1j*rng.standard_normal(self.N)
        z=z/norm(z)+col/norm(col)
        z=z/norm(z)
        # Full-space Hermitian Lanczos to resolve near-degeneracies, then plain power.
        op=LinearOperator((self.N,self.N),matvec=self.apply,dtype=self.dtype)
        eig,U=eigsh(op,k=2,which='LA',tol=1e-12,ncv=32,v0=z,maxiter=3000)
        z=U[:,eig.argmax()]
        for _ in range(8):
            z=self.apply(z);z/=norm(z)
        y=self.apply(z);w=float(np.vdot(z,y).real);res=norm(y-w*z)
        assert res<5e-9 and abs(w-eig.max())<1e-9,(res,w,eig)
        ans=dict(N=self.N,W=w,dW=w-W,res=res,W2=eig.min())
        if explicit:
            # construct physical projectors again by explicit standard Bell positions
            M=explicit_projectors(self.U)
            d=np.linalg.norm(M@z-y)
            top=sla.eigvalsh(M,subset_by_index=[self.N-1,self.N-1])[0]
            assert d<1e-9 and abs(top-w)<1e-9,(d,top,w)
            ans.update(full_dense=top,full_diff=abs(top-w),Mv_error=d)
        return ans

def explicit_projectors(Us):
    """Explicit Bell projector using physical output bits, including reordering
       of the tested second slot in Uq and Vp. Returns an N by N matrix."""
    Up,Uq,Vp,Vq=Us;na,nb=len(Up),len(Vp);a,b=na//4,nb//4;N=4*na*nb
    M=np.zeros((N,N),dtype=np.result_type(*Us))
    Ia,Ib=np.eye(na),np.eye(nb)
    for which,(U,V) in enumerate([(Ia,Ib),(Ia,Ib),(Up,Vp@swap_rows(nb)),(Uq@swap_rows(na),Vq)]):
        D=np.zeros((N,4*a*b),dtype=M.dtype)
        for i in [0,1]:
            for j in [0,1]:
                for u in [0,1]:
                    for v in [0,1]:
                        qa,qb=[(2*i+j,2*u+v),(2*u+v,2*i+j),(2*i+v,2*u+j),(2*u+j,2*i+v)][which]
                        pos=slice((2*i+j)*na*nb,(2*i+j+1)*na*nb)
                        col=slice((2*u+v)*a*b,(2*u+v+1)*a*b)
                        D[pos,col]=np.kron(U[:,qa*a:(qa+1)*a],V[:,qb*b:(qb+1)*b])/2
        assert norm(D.conj().T@D-np.eye(4*a*b))<1e-9
        M+=D@D.conj().T/4
    return M

def check(path,explicit=False):
    Us,xp,xq,val=read(path)
    model=Full(Us)
    a,col=model.metrics(xp,xq)
    a.update(model.power(col,explicit=explicit))
    a.update(file=str(path),f_report=val,df=a['f']-val)
    assert abs(a['df'])<2e-9,(path,val,a['f'])
    assert a['W']+1e-9>=a['Wcol']
    if a['W']>W+2e-10:print('CANDIDATE ACTUAL WIN',path,file=sys.stderr)
    return a

if __name__=='__main__':
    for path in sys.argv[1:]:
        a=check(path,explicit=('_gen_' in path or os.environ.get('DENSE')=='1'))
        print(json.dumps(a,default=float),flush=True)
