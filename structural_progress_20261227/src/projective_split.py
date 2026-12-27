"""Independent finite-dimensional dual exploration when E=K*K is a projection.
Zero physical output rows and orthogonal high/low encoding are imposed on B.
No claim of certification is made for the floating-point solver."""
import projected_spin
from leak_dual import *
def geometry():
    P8=b.reshape(8,8)/2
    P=np.kron(P8,np.eye(8))
    T=np.zeros((32,2))
    for a in range(2):
        for i in range(2):
            for j in range(2):
                T[(2*a+j)*8+4*i+2*(1-i)+j,a]=(-1)**i/2
    assert np.linalg.norm(T.T@T-np.eye(2))<1e-13
    P5=R5@T@T.T@R5.T
    assert np.linalg.norm(P5@M5-M5@P5)<1e-12
    return P,P5,T
PH,PK,T0=geometry()
def extra_space():
    pairs=[]
    for j,uu in enumerate(big6):
        h=uu.T@PH@uu
        ev,v=np.linalg.eigh(h)
        assert np.max(np.minimum(abs(ev),abs(ev-1)))<1.e-8
        L=chain(uu@v[:,ev>.5],j);B=chain(uu@v[:,ev<.5],j)
        for i in range(len(L[0].T)):
            for l in range(len(B[0].T)):
                c=sum(np.outer(u[:,i],s[:,l]) for u,s in zip(L,B))
                pairs.append(c+c.T)
    return np.array(pairs)
U0=extra_space()
def series(n,omit):
    out=[]
    for u in T5:
        v=u[0]
        Z=v.T@(np.eye(32)-PK)@v
        ev,b0=np.linalg.eigh(Z)
        assert np.min(np.abs(ev-.5))>.49
        out.append(b0[:,ev>.5] if omit else np.eye(len(ev)))
    return out
def model(addCross=True,omit=True):
    items=plist('free')
    n0=1+sum(len(Z[0].T)*(len(Z[0].T)+1)//2 for _,Z in items)
    n=n0+(len(U0) if addCross else 0)
    sub5=series(n0,omit)
    def sl(x,em=0.,target=1.,save=False):
        B,mats=unpack(x[:n0],items)
        for i,u in enumerate(sub5, start=len(mats)-len(T5)):
            mats[i]=u.T@mats[i]@u
        pi=W.T@B['P']@W;qi=B['Q'];l0=R5.T@B['L']@R5
        X=np.einsum('i,ijk->jk',x[n0:],U0) if addCross else np.zeros((64,64))
        y=np.kron(I,B['L'])+X
        ell=l0.reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
        D=x[0]*sc-(np.outer(p,ell)+np.outer(ell,p))/2-shape(pi)-target*(G+em/2)*f_v
        C=target*(f_r-em*np.outer(b,b)/8)+shape(qi)
        for et in [1,-1]:
            H=W@(D-et*C@R)@W.T
            U=B['U',et]
            for sign in [-1,1]:
                Z=y+sign*U
                for basis in high(et):
                    u=basis[0];mats.append(u.T@Z@u)
            H+=(U@F+F@U)/2
            for d,sgn,us in raw:
                if et==sgn:
                    t=us[0];mats.append(t.T@H@t)
        if save:
            p1,q1,l1,nn,uu=orig(B)
            return dict(P=p1,Q=q1,L=l1,U=uu,X=W.T@X@W,T=x[0],em=em,x=x)
        return mats
    pr=lambda a:np.concatenate([pack(k) for k in a])
    A=np.array([-pr(sl(x,target=0)) for x in np.eye(n)]).T
    A[abs(A)<2e-11]=0.
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-10;ss.max_iter=150
    cv=sp.csc_matrix((n,n));M=sp.csc_matrix(A);obj=np.eye(n)[0]
    cs=[cb.PSDTriangleConeT(len(u)) for u in sl(np.zeros(n))]
    def run(em=0.):
        prob=cb.DefaultSolver(cv,obj,M,pr(sl(np.zeros(n),em=em)),cs,ss)
        sol=prob.solve();x=np.array(sol.x)
        mins=np.array([np.linalg.eigvalsh(q)[0] for q in sl(x,em=em)])
        print('split',addCross,omit,'n',n,'em',em,sol.status,sol.iterations,'T',x[0],'gap',x[0]-S,'min',mins.min(),'max',abs(x).max(),flush=True)
        name='checks/split_'+str(int(addCross))+str(int(omit))+'_'+str(round(10000*em))
        np.savez(name+'.npz',**sl(x,em=em,save=True))
    return run
def test():
    from adversary import qr,rand,norm,cubic
    rng=np.random.default_rng(5971344)
    errors=[]
    for h in range(1,5):
        A,x=cubic(4*h,h)
        keep=np.flatnonzero(x.diagonal());k=len(keep)
        A=A[:,np.r_[keep,keep+4*h]]
        for complex0 in [0,1]:
            for _ in range(8):
                V=qr(rand(rng,(k,k),complex0))
                V1=qr(rand(rng,(2*h,2*h),complex0))
                U=np.kron(np.eye(4),V1)@A@np.kron(np.eye(2),V)
                y=np.exp(rng.uniform(-10,0,k));y/=norm(y)
                C=U.reshape(4,2*h,2,k).transpose(2,0,1,3)[::-1].copy()
                C[1]*=-1;C=C.reshape(8,2*h,k)
                E=np.einsum('ajk,bjl,l->abkl',C.conj(),C,y).reshape(64,-1)
                BB=(E@E.conj().T).real
                rho=np.einsum('ajk,bjk,k->ab',C.conj(),C,y**2).real
                res=np.kron(np.eye(4),rho)-partial(BB)
                errors.append([norm(res@T0),norm(PH@BB-BB@PH),norm(kill@E)])
    errors=np.array(errors)
    assert np.max(errors)<1.e-11
    print('PASS projection restrictions',len(errors),errors.max(axis=0),'cross dimension',len(U0),flush=True)
if __name__=='__main__':
    test()
    for a0,b0 in [(True,True),(True,False),(False,True)]:
        q=model(a0,b0)
        for c in ([0,.03,.1,.2] if a0 and b0 else [0.]):q(c)

