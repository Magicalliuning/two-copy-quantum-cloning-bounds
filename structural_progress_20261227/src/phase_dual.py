"""Exploration via diagonal phase rotations of the Takagi spectrum.
Physical two-copy Hilbert-Schmidt matrices only. Finite samples of phase
constraints are NOT certified bounds for the continuous problem.
"""
from leak_dual import *
def basis_mats(u,imag=False):
    d=u[0].shape[1];i,j=np.tril_indices(d,-1 if imag else 0)
    r=np.arange(len(i));A=np.zeros((len(r),d,d))
    A[r,i,j]=1;A[r,j,i]=-1 if imag else 1
    return A,sum(t@A@t.T for t in u)
def design(freq,imag):
    st=1;spec=[]
    def add(t,u,f=0):
        nonlocal st
        a0,B0=basis_mats(u);r0=slice(st,st+len(B0));st+=len(B0)
        if f and imag:
            a1,B1=basis_mats(u,True);r1=slice(st,st+len(B1));st+=len(B1)
        else:a1=B1=r1=None
        spec.append((t,f,(a0,B0,r0),(a1,B1,r1)))
    for u in T5:add('L',u)
    for a in (0,)+tuple(freq):
        for t in ['P','Q']:
            for u in groups6:add(t,u,a)
    return st,spec
def packfield(H):
    n=len(H[0]);i,j=np.tril_indices(n)
    return H[:,i,j].T*np.where(i==j,1.,np.sqrt(2))[:,None]
def reshape3(Y):
    return Y.reshape(len(Y),8,8,8,8).swapaxes(2,3).reshape(len(Y),64,64)
def phase_build(freq,imag=True,extra=(),dispersion=None):
    n,spec=design(freq,imag)
    nextra=n
    n+=sum(len(a) for a,_,_ in extra)
    cones=[];rows=[]
    # variable n is an affine constant
    def blank(d=64):return np.zeros((n+1,d,d))
    def add(Z):
        G0=packfield(Z)
        G0[abs(G0)<1e-11]=0.
        rows.append(sp.csc_matrix(G0));cones.append(len(Z[0]))
    Y=blank();T=blank()
    T[0]=sc;T[n]=-G*f_v
    if dispersion is not None:
        C0=2*dispersion
        assert np.allclose(F@C0@F,C0,atol=1.e-13)
        Y[n]=W@C0@W.T
        T[n]-=C0
    H={};Q={}
    for q in (0,)+tuple(freq):
        for h in ([0,1] if q and imag else [0]):H[q,h]=blank();Q[q,h]=blank()
    Q[0,0][n]=-f_r
    for unit_basis,cost_h,cost_q in extra:
        d=unit_basis.shape[-1]
        z=blank(d);sl=slice(nextra,nextra+len(unit_basis))
        z[sl]=unit_basis;add(z)
        T[sl]-=cost_h
        Q[0,0][sl]-=cost_q
        nextra+=len(unit_basis)
    assert nextra==n
    for typ,fq,real,im in spec:
        v,A0,idx0=real;sz=len(v[0])
        z=blank(sz if im[0] is None else 2*sz);z[idx0,:sz,:sz]=v
        if im[0] is not None:
            a,bi,idx1=im
            z[idx0,sz:,sz:]=v
            z[idx1,:sz,sz:]=-a;z[idx1,sz:,:sz]=a
        add(z)
        if typ=='L':
            ell=(R5.T@A0@R5).reshape(len(A0),4,8,4,8).trace(axis1=1,axis2=3).reshape(len(A0),64)
            T[idx0]-=(p[None,:,None]*ell[:,None,:]+p[None,None,:]*ell[:,:,None])/2
            Y[idx0,:32,:32]=A0;Y[idx0,32:,32:]=A0
        else:
            for h,(_,B,sl) in enumerate((real,im)):
                if sl is None or not len(B):continue
                if typ=='P':H[fq,h][sl]=-reshape3(W.T@B@W)
                else:Q[fq,h][sl]=-reshape3(B)
    H[0,0]+=T
    # Form once in the spin basis, before projecting to multiplicity spaces.
    coeff={}
    for sign in (1,-1):
        coeff[sign]={k:W@(a+sign*Q[k]@R)@W.T for k,a in H.items()}
        for d,et,us in raw:
            if et!=sign:continue
            u=us[0]
            # Only the diagonal Hermitian component needs the p direction.
            parity=round(u[:,0]@F@u[:,0])
            if parity!=-sign:continue
            Z=sum(P for (q,h),P in coeff[sign].items() if h==0)+Y
            add(u.T@Z@u)
    # The projection for all non-diagonal blocks is x-dependent but low dimensional.
    yy=F@Y@F
    dep=[]
    for sign in (1,-1):
        for zz in base:
            u=zz[0]
            erows=[packfield(u.T@A@u) for A in (Y,yy)]
            d1={k:packfield(u.T@a@u) for k,a in coeff[sign].items()}
            dep.append((len(u.T),erows,d1))
    m0=len(rows);c0=len(cones)
    def make(ts):
        del rows[m0:];del cones[c0:]
        for theta in ts:
            h0=np.exp(theta)
            for sz,(v,w),H0 in dep:
                z=(h0*v+w/h0)/2
                for (omega,which),a in H0.items():
                    z+=(np.sin(omega*theta) if which else np.cos(omega*theta))*a
                z[abs(z)<1e-11]=0.
                rows.append(sp.csc_matrix(z));cones.append(sz)
        return sp.vstack(rows,format='csc'),cones[:]
    def evaluate(x,grid):
        out=[]
        xx=np.r_[x,1.]
        for sz,(v,w),H0 in dep:
            a=np.exp(grid)[:,None]
            vals=(a*(v@xx)[None,:]+(w@xx)[None,:]/a)/2
            for (omega,which),t0 in H0.items():
                vals+=(np.sin(omega*grid) if which else np.cos(omega*grid))[:,None]*(t0@xx)[None,:]
            Z=np.zeros((len(grid),sz,sz))
            i,j=np.tril_indices(sz)
            Z[:,i,j]=Z[:,j,i]=vals/np.where(i==j,1.,np.sqrt(2))
            out.append(np.linalg.eigvalsh(Z)[:,0])
        return np.array(out)
    return n,make,evaluate
def runphase(tag,freq,imag,passes):
    initial=np.array([0.,.25,.5,.75,np.log(S/2),1.25,1.65,2.2,3.2,5.4])
    ts=initial
    grid=np.linspace(0,7,1401)
    n,make,evaluate=phase_build(freq,imag)
    for round0 in range(passes):
        F0,shapes=make(ts)
        A=-F0[:,:-1];bb=F0[:,-1].toarray().ravel()
        print('run',tag,round0,'freq',freq,'imag',imag,'theta',len(ts),'shape',A.shape,'nnz',A.nnz,flush=True)
        cs=[cb.PSDTriangleConeT(d) for d in shapes]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1e-8;ss.max_iter=100
        prob=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],A,bb,cs,ss)
        sol=prob.solve();x=np.array(sol.x)
        mins=evaluate(x,grid)
        worst=np.argmin(mins,axis=1)
        print('phase',tag,sol.status,sol.iterations,round(x[0],10),'gap',round(x[0]-S,10),'min sampled',mins.min(),'worst',list(zip(grid[worst].round(4).tolist(),mins.min(axis=1).round(6).tolist())),flush=True)
        np.savez('checks/phase_'+tag+'.npz',x=x,grid=grid,mins=mins,ts=ts,freq=freq,imag=imag)
        if mins.min()>-1e-7:break
        ii=mins.min(axis=1).argsort()[:2]
        ts=np.unique(np.r_[ts,grid[worst[ii]]])
if __name__=='__main__':
    w=np.pi/np.log(S/2)
    names=sys.argv[1:] or ['none','real','complex']
    for name in names:
        freq={'none':[],'real':[w],'complex':[w],'half':[w/2],'mix':[w/2,w],'low':[.45],'lowhigh':[.45,w],'double':[w,2*w],'thirds':[w/3,2*w/3,w]}[name]
        runphase(name,freq,name!='real',2)

