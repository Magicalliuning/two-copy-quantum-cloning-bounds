"""Three-output control with independent phases on the residual spectrum.
Exploratory finite theta grids only; not a continuous proof."""
from control_leak import *
import sys
from phase_dual import packfield,basis_mats,reshape3
def buildphase(freq,imag=True):
    v=1;items=[]
    def put(A,kind,s=0):
        nonlocal v
        x,y=basis_mats([A.T]);a=slice(v,v+len(x));v+=len(x)
        if s and imag:
            x1,y1=basis_mats([A.T],True);a1=slice(v,v+len(x1));v+=len(x1)
        else:x1=y1=a1=None
        items.append((kind,s,(x,y,a),(x1,y1,a1)))
    put(np.eye(9),'L')
    for s in [0.]+list(freq):
        for h in ['p','q']:
            for A in [B,Z]:put(A,h,s)
    n=v
    def empty(d=9):return np.zeros((n+1,d,d))
    s0=[];z0=[]
    def add(h):
        a=packfield(h);a[abs(a)<1e-11]=0
        s0.append(sp.csc_matrix(a));z0.append(len(h[0]))
    L=empty();U={};V={}
    for w in [0.]+list(freq):
        for h in ([0,1] if w and imag else [0]):U[w,h]=empty();V[w,h]=empty()
    U[0,0][0]=np.outer(t,t)/2
    U[0,0][n]=-np.outer(D+J,D+J)-G*(np.outer(t,D+P+T)+np.outer(D+P+T,t))/2
    V[0,0][n]=-np.outer(D-J,D-J)
    for kind,s,real,im in items:
        x,y,a=real;d=len(x[0]);h=empty(d if im[0] is None else 2*d);h[a,:d,:d]=x
        if im[0] is not None:
            x1,y1,a1=im;h[a,d:,d:]=x;h[a1,d:,:d]=x1;h[a1,:d,d:]=-x1
        add(h)
        if kind=='L':
            L[a]=y
            ell=y.reshape(len(y),3,3,3,3).trace(axis1=1,axis2=3).reshape(len(y),9)
            U[0,0][a]-=(t[None,:,None]*ell[:,None,:]+t[None,None,:]*ell[:,:,None])/2
        else:
            for h0,(_,z,i) in enumerate([real,im]):
                if z is not None and len(z):
                    r=z.reshape(len(z),3,3,3,3).swapaxes(2,3).reshape(len(z),9,9)
                    U[s,h0][i]-=r;V[s,h0][i]-=(1 if kind=='p' else -1)*r
    for H,A,l in [(U,B,L),(V,C,sgn@L@sgn)]:
        add(A@(sum(z for (w,ai),z in H.items() if ai==0)+l)@A.T)
    dep=[]
    for H,A,l in [(U,LG,L),(V,L0,sgn@L@sgn)]:
        a=packfield(A@l@A.T);b0=packfield(A@flip@l@flip@A.T)
        ext={k:packfield(A@r@A.T) for k,r in H.items()}
        dep.append((a,b0,ext))
    def make(ts):
        mats=s0[:];sh=z0[:]
        for x in ts:
            for a,b0,ext in dep:
                z=(np.exp(x)*a+np.exp(-x)*b0)/2
                for (w,ai),y in ext.items():z+=(np.sin(w*x) if ai else np.cos(w*x))*y
                z[abs(z)<1e-11]=0
                mats.append(sp.csc_matrix(z));sh.append(8)
        return sp.vstack(mats,format='csc'),sh
    def score(x,grid):
        z=np.r_[x,1];s=[]
        for a,b0,ext in dep:
            y=(np.exp(grid[:,None])*(a@z)+np.exp(-grid[:,None])*(b0@z))/2
            for (w,ai),q0 in ext.items():y+=(np.sin(w*grid[:,None]) if ai else np.cos(w*grid[:,None]))*(q0@z)
            i,j=np.tril_indices(8)
            Y=np.zeros((len(grid),8,8))
            Y[:,i,j]=Y[:,j,i]=y/np.where(i==j,1.,np.sqrt(2))
            s.append(np.linalg.eigvalsh(Y)[:,0])
        return np.array(s)
    return n,make,score
def run(freq,imag=True,passes=3):
    n,make,score=buildphase(freq,imag)
    ts=np.array([0.,.24,.45,.64,.8,np.log(S/2),1.10,1.25,1.5,2,2.6,3.5,5.4])
    grid=np.linspace(0,8,4001)
    for it in range(passes):
        M0,dims=make(ts)
        cs=[cb.PSDTriangleConeT(d) for d in dims]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2.e-10;ss.max_iter=150
        prob=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],-M0[:,:n],M0[:,-1].toarray().ravel(),cs,ss)
        sol=prob.solve();x=np.array(sol.x)
        Y=score(x,grid)
        j=Y.argmin(axis=1)
        print('freq',freq,'it',it,n,len(ts),sol.status,sol.iterations,'val',x[0],'delta',x[0]-S,'worst',Y.min(),'at',grid[j],flush=True)
        ts=np.unique(np.r_[ts,grid[j]])
        if Y.min()>-1.e-9:break
    return x,ts
if __name__=='__main__':
    w=np.pi/np.log(S/2)
    for arg in sys.argv[1:] or ['none','half','whole','low','mix']:
        x,ts=run({'none':[],'half':[w/2],'whole':[w],'low':[.5],'mix':[w/2,w],'double':[w,2*w]}[arg])
        np.savez('checks/ctrlphase_'+arg+'.npz',x=x,ts=ts)

