"""Python harness for C Cayley ascent. Row-by-row verification is independent of C."""
from adversary import *
from full_space import Full,swap_rows,W
from reduced import input_signed
import ctypes as ct
import scipy.linalg as sla
from glob import glob
_C=ct.c_int;_D=ct.c_double;_V=ct.c_void_p
_blas=ct.CDLL(str(Path(glob("deps/scipy.libs/libscipy_openblas-*.so")[0]).resolve()),mode=ct.RTLD_GLOBAL)
opt=[]
for _ic in (0,1):
    _lib=ct.CDLL(f"./bin/cayley{_ic}.so")
    _lib.run.argtypes=[_C]*4+[_D]*6+[_V]*4
    _lib.run.restype=_C;opt.append(_lib)
def cay(A,X,it=0,lam=0.,rho=0.,goal=0.,neg=0,tol=2e-8,hit=S+1e-10):
    ic=int(np.iscomplexobj(A) or np.iscomplexobj(X))
    dt=np.complex128 if ic else np.float64
    A=np.array(A,dtype=dt,order="C",copy=True)
    X=np.array(X,dtype=dt,order="C",copy=True)
    n=len(A);d=len(X)
    assert A.shape==(n,2*d) and X.shape==(d,d)
    gr=np.zeros(n*n+d*d,dtype=dt);out=np.zeros(9)
    t=opt[ic].run(n,d,int(neg),it,G,lam,rho,goal,tol,hit,*(a.ctypes.data for a in (A,X,gr,out)))
    assert t==0,t
    r=dict(zip(('f','r','v','m0','obj','grad','it','best','hit'),out.tolist()))
    assert np.all(np.isfinite(out))
    r['it']=int(r['it']);r['hit']=bool(r['hit'])
    return A,X,r,gr
def independent(A,X,lam=0.,rho=0.,goal=0.,neg=0):
    f,r,v=joint(A,X,neg,der=False)
    m=len(A)//2;d=len(X)
    K=(A[:m,:d]+A[m:,d:])/2
    R=K@X@K.T
    m0=2*(v-dot(R,R))
    return np.array([f,r,v,m0,f+lam*m0-rho*(m0-goal)**2])
def verify(A,X,r,lam=0.,rho=0.,goal=0.,neg=0,physical=False):
    n=len(A);B,Z=complete(A,X)
    unit=norm(B.conj().T@B-np.eye(n),np.inf);assert unit<1e-10
    assert norm(Z-Z.T)<1e-10 and abs(norm(Z)-1)<1e-10
    V=independent(A,X,lam,rho,goal,neg)
    err=max(abs(np.array(list(r.values())[:5])-V))
    assert err<2e-10,(r,V)
    assert -1e-10<=V[3]<=1+1e-10
    if physical:
        C=swap_rows(n,neg)@B;model=Full((B,C,C,B))
        a,col=model.metrics(Z,Z)
        assert max(abs(a[j]-r[j]) for j in ('f','r','v'))<1e-9
        if r["f"]>S+1e-10 or neg:
            pp=model.power(col,explicit=(model.N<=1024))
            print('full check',neg,pp,flush=True)
            if neg:assert pp['W']<W
    return unit,err
def test():
    rng=np.random.default_rng(388990103)
    count=0;worst=np.zeros(5);A0,_,X0=input_signed()
    for ic in (0,1):
        for m in (4,6,10,16,24):
            n=2*m
            for d in sorted(set((1,3,m//2,m))):
                for neg in (0,1):
                    A=qr(rand(rng,(n,2*d),ic));X=normalized(rand(rng,(d,d),ic))
                    for lam,rho,g0 in ((0.,0.,0.),(.241,3.,.13)):
                        B,Z,r,gr=cay(A,X,0,lam,rho,g0,neg)
                        u,er=verify(B,Z,r,lam,rho,g0,neg)
                        ge=0.
                        if not lam:
                            gp=joint(A,X,neg)[3]
                            ge=norm(gr-gp)
                            assert ge<1e-11
                        for j in range(3):
                            W=rand(rng,(n,n),ic);W=W-W.conj().T;W=W/norm(W)
                            Y=normalized(rand(rng,X.shape,ic));Y-=dot(Y,X)*X
                            if j==0:W*=0
                            if j==1:Y*=0
                            P=np.r_[W.ravel(),Y.ravel()]
                            def fd(t):
                                U=sla.solve(np.eye(n)-t*W/2,np.eye(n)+t*W/2)
                                return independent(U@A,normalized(X+t*Y),lam,rho,g0,neg)[-1]
                            h=1.5e-5
                            dif=abs((fd(h)-fd(-h))/(2*h)-dot(P,gr))
                            assert dif<5e-8,(dif,m,d,ic,neg)
                            count+=1;worst=np.maximum(worst,[u,er,ge,dif,0])
                        B,Z,r,_=cay(A,X,8,lam,rho,g0,neg,hit=100.)
                        u,er=verify(B,Z,r,lam,rho,g0,neg)
                        assert r["obj"]>=independent(A,X,lam,rho,g0,neg)[-1]-1e-10
                        worst=np.maximum(worst,[u,er,0,0,abs(norm(Z)-1)])
        A=qr(A0+.0001*rand(rng,A0.shape,ic));X=normalized(X0+.0001*rand(rng,X0.shape,ic))
        B,Z,r,_=cay(A,X,160,neg=1,hit=100.)
        verify(B,Z,r,neg=1,physical=True)
        assert r["f"]>S+.0044
        _,_,rr,_=cay(B,Z,5,neg=1)
        assert rr['hit'] and rr["it"]==0
        print('n_neg=1 control',ic,r,flush=True)
        for m in (4,10,24):
            A,X=cubic(m,max(1,m//4))
            B,Z,r,gr=cay(A.astype(complex if ic else float),X,1)
            assert not r['hit'] and abs(r['f']-S)<1e-13 and norm(gr)<1e-12
        for m in (4,12,24):
            c=time.monotonic()
            for t in range(10):
                A,X,tag=start(m,ic,rng,t)
                B,Z,r,gr=cay(A,X,160)
                verify(B,Z,r,physical=True)
                if r["hit"]:np.savez(f"data/caytest_{m}_{ic}_{t}.npz",A=complete(B,Z)[0],X=complete(B,Z)[1],**r)
                assert not r["hit"]
            print('timing ic,m,10 starts/160 cap,sec',ic,m,round(time.monotonic()-c,4),flush=True)
    print('PASS C Cayley selftest directions',count,'worst unit,score,grad,FD,norm',worst,flush=True)
if __name__=='__main__':test()
