"""Direct challenges initialized in the reduced two-matrix picture. All final gates
are unsigned; a signed seed only supplies a 2k x 2k compression for testing.
"""
from reduced import *
from adversary import cubic
def embed(Q,m):
    a,b=len(Q)//2,m
    Z=np.zeros((2*b,2*b),dtype=Q.dtype)
    ids=np.r_[np.arange(a),b+np.arange(a)]
    Z[np.ix_(ids,ids)]=Q
    return Z
def proj(rng,d,r,ic):
    U=qr(rand(rng,(d,r),ic));return U@U.conj().T
def problem(rng,k,ic,t,ps,xs):
    n=2*k;m=4*k
    family=t%10
    rho=10**rng.uniform(-3,-.05)
    X=np.diag(np.exp(rng.uniform(-1,1,size=k)))
    if family==0:
        P=proj(rng,n,int(rng.integers(1,n)),ic);tag='random_projection'
    elif family==1:
        Q=qr(rand(rng,(n,n),ic))
        lam=rng.beta(.25,.25,size=n);P=(Q*lam)@Q.conj().T;tag='fractional'
    elif family==2:
        a=rng.uniform(.0,.5);b=rng.uniform(.5,1.)
        P=a*np.eye(n)+(b-a)*proj(rng,n,int(rng.integers(1,n)),ic);tag='two_levels'
    elif family in (3,4):
        # Control decompositions, independently rotated with potentially different ranks.
        A=proj(rng,k,int(rng.integers(1,k)),ic)
        B=proj(rng,k,int(rng.integers(1,k)),ic)
        O=np.zeros_like(A)
        P=np.block([[A,O],[O,B]])
        if family==4:
            U=qr(np.eye(n)+rho*rand(rng,(n,n),ic)/np.sqrt(n))
            P=U@P@U.conj().T
        tag='control' if family==3 else 'broken_control'
    elif family in (5,6) and k>=3:
        A,X0=cubic(4);j=np.array([0,1,3,4,5,7])
        P0=embed(sing(A)[np.ix_(j,j)],k)
        X=np.diag(np.r_[1.,2/S,1.,np.full(k-3,rho)])
        if family==5:
            U=qr(np.eye(n)+rho*rand(rng,(n,n),ic)/np.sqrt(n))
            P=U@P0@U.conj().T;tag='cubic_orbit'
        else:
            P=(1-rho)*P0+rho*proj(rng,n,k,ic);tag='cubic_segment'
    elif family in (7,8,9) and k>=4:
        P0=embed(ps if rng.integers(2) else np.eye(8)-ps,k)
        X=np.zeros((k,k));X[:4,:4]=xs
        if family==7:
            P=(1-rho)*P0+rho*proj(rng,n,k,ic);tag='signed_segment'
        elif family==8:
            A,_=cubic(4);P1=embed(sing(A),k)
            P=(1-rho)*P1+rho*P0;tag='bridge'
        else:
            U=qr(np.eye(n)+rho*rand(rng,(n,n),ic)/np.sqrt(n))
            P=U@P0@U.conj().T;tag='signed_orbit'
    else:
        # Covariant Bell poles and noncommuting dilations.
        P=proj(rng,n,1+t//10%(n-1),ic)
        X=np.eye(k);tag='uniform_state'
    noise=10**rng.uniform(-4,-.5) if family not in (7,8,9) else rho/2
    X=normalized(X+noise*rand(rng,(k,k),ic)/np.sqrt(k))
    return P,X,tag
def main(k,ic,count,its,seed):
    rng=np.random.default_rng(seed);_,ps,xs=input_signed()
    prefix='data/compress_'+('C' if ic else 'R')+str(k)+'_'+str(seed)
    start=time.monotonic();best=-1.
    with open(prefix+'.jsonl','x') as log:
        for t in range(count):
            P,X,tag=problem(rng,k,ic,t,ps,xs)
            A,v=maximize_v(P,X,rng,rounds=20,tol=2e-9)
            f0=reduced_r(P,X)+4*G*v
            if t%3==2:
                A,X,_=optimize(A,X,iters=32,g=G*rng.uniform(.45,1.55))
            A,X,d=optimize(A,X,iters=its,tol=2e-8)
            d.update(f0=float(f0),m=4*k,ic=ic,k=k,tag=tag,seed=seed,t=t)
            assert np.isfinite(d['f'])
            if d['f']>best or d['f']>S+1e-10:
                B,Y=complete(A,X);C=swap_rows(len(B))@B
                model=Full((B,C,C,B));mt,col=model.metrics(Y,Y)
                assert abs(mt['f']-d['f'])<1e-10
                if d['f']>best:
                    best=d['f'];out=dict(A=B,X=Y,**d)
                if d['f']>S+1e-10:
                    res=model.power(col)
                    print('CANDIDATE',d,res,flush=True)
                    np.savez(prefix+f'_candidate{t}.npz',A=B,X=Y,**d)
            print(json.dumps(d),file=log,flush=True)
        np.savez(prefix+'.npz',**out)
    print(prefix,'count',count,'iters',its,'best',format(best,'.16g'),'delta',format(best-S,'+.4g'),'tag',out['tag'],'sec',round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
