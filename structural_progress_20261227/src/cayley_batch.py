"""Fixed-seed unsigned stress tests. Also takes positive-m0 detours.
Each reported final score is reorthogonalized, recomputed through physical Bell
isometries and checked for both a mixed hit and a physical column hit.
"""
from cayley import *
from dense_checks import family
def init(m,ic,rng,t):
    n=2*m;p=m//2
    mode=t%32
    if mode<10:
        return start(m,ic,rng,mode)
    if mode<16:
        A=qr(rand(rng,(n,n),ic))
        if mode in (10,11): X=np.eye(m)
        elif mode==12:X=np.diag(np.exp(rng.uniform(-5,0,size=m)))
        else:X=rand(rng,(m,m),ic)
        return A,normalized(X),'haar'+str(mode)
    amp=10**rng.uniform(-3.1,-.3)
    if mode==16:
        # A dense perturbation of the original signed seed, evaluated only with ordinary swap.
        A0,_,X0=input_signed()
        A=np.eye(n);X=np.zeros((m,m))
        for a in range(p//2):
            idx=np.array([m*i+p*b+2*a+e for i in (0,1) for b in (0,1) for e in (0,1)])
            A[np.ix_(idx,idx)]=A0
            X[np.ix_(idx[:4],idx[:4])]=X0*rng.choice([-1.,1.])
        tag="old_seed_unsigned"
    elif mode in (17,18,19):
        h=p//2
        groups=[[h],[1]*h,[int(rng.integers(1,h+1))]][mode-17]
        A,X,_=family(rng,p,groups,ic)
        U=qr(rand(rng,(m,m),ic))
        A=A@np.kron(np.eye(2),U);X=U.conj().T@X@U.conj()
        tag="axis_family"
    elif mode in (20,21):
        # Force paired eigenbases of two random test-bit controlled projections.
        q=int(rng.integers(0,p+1))
        M=np.zeros((n,n),dtype=complex if ic else float)
        for a in (0,1):
            Q=qr(rand(rng,(m,m),ic))
            z=[q,p-q][a];startcol=a*m
            M[(q if a else 0):(q if a else 0)+z,startcol:startcol+m]=Q[:z]
        P=M[:p].conj().T@M[:p]
        e,U=np.linalg.eigh(P);L=U[:,:n-p]
        C=qr(rand(rng,(3*p,n-p),ic))@L.conj().T
        from reduced import restore
        A=restore(M[:p],C)
        X=rand(rng,(m,m),ic);tag='two_reflections'
    elif mode in (22,23):
        Q=qr(rand(rng,(m,m),ic))
        R=qr(rand(rng,(m,m),ic))
        if mode==22:R=Q.copy()
        A=sla.block_diag(Q,R);X=rand(rng,(m,m),ic)
        tag='controlled_transmission'
    elif mode in (24,25):
        # Perturb a low-rank carrier and optimize all remaining columns.
        z=np.load(f"data/compress_{'C' if ic else 'R'}2_{279021+ic}.npz")
        if m>=8:
            A=np.eye(n,dtype=z['A'].dtype)
            ids=np.array([a*p+i for a in range(4) for i in range(4)])
            A[np.ix_(ids,ids)]=z['A']
            X=np.zeros((m,m),dtype=z['X'].dtype);X[np.ix_(ids[:8],ids[:8])]=z['X']
            tag='rank2_release'
        else:
            A=qr(rand(rng,(n,n),ic));X=np.diag([1.,.35]+[0.]*(m-2))
            tag='rank2_release_small'
    elif mode in (26,27,28):
        d=min(m,int(rng.integers(2,7)))
        A=qr(rand(rng,(n,2*d),ic));X=normalized(rand(rng,(d,d),ic))
        if mode==27:
            B,Z=complete(A,X)
            A=B;X=Z;tag='low_release'
        else:return A,X,'low_stiefel'
    else:
        # Real starts in complex groups need explicit imaginary perturbations.
        A=qr(rand(rng,(n,n),False));X=normalized(rand(rng,(m,m),False));tag='real_release'
        if mode==31:
            A=np.eye(n)[:,rng.permutation(n)]*rng.choice([-1.,1.],n)
            X=np.diag(rng.choice([-1.,1.],m));tag='random_monomial'
    return qr(A+amp*rand(rng,(n,n),ic)/np.sqrt(n)),normalized(X+amp*rand(rng,(m,m),ic)/m),tag
def prepare(A,X,r):
    B,Y=complete(qr(A),normalized(X));n=len(B)
    C=swap_rows(n)@B
    M=Full((B,C,C,B));a,col=M.metrics(Y,Y)
    v=independent(B,Y)
    assert norm(B.conj().T@B-np.eye(n))<2e-12
    assert max(abs(a[t]-v[i]) for i,t in enumerate(('f','r','v')))<1e-11
    assert abs(a['f']-r['f'])<1e-10
    return B,Y,M,a,col,v
def batch(m,ic,tr,steps,seed):
    rng=np.random.default_rng(seed)
    tag=f"cayley_{'C' if ic else 'R'}{m:02d}_{seed}"
    path='data/'+tag
    best=-10.;wratio=1000.;bestfail=-10.;st=time.monotonic();worst=0.;cases=0;pre=0
    peak=-100.;pos=0;ratio_out=fail_out=None
    assert 'PASS C Cayley' in Path("logs/cayley_test.log").read_text()
    with open(path+".jsonl","x") as log:
        for t in range(tr):
            A,X,who=init(m,ic,rng,t)
            assert int(np.iscomplexobj(A))==ic and norm(A.conj().T@A-np.eye(A.shape[1]))<1e-10
            record=dict(m=m,ic=ic,t=t,k=len(X),seed=seed,tag=who)
            def evaluate(A,X,d,phase):
                nonlocal cases,wratio,ratio_out,bestfail,fail_out,worst
                B,Z,M,a,col,vv=prepare(A,X,d)
                worst=max(worst,abs(d['f']-a['f']))
                z={k:float(a[k]) for k in ('f','r','v','Wcol','Dpq','Dab')}
                z.update(m0=float(vv[3]),phase=phase,raw=d['f'],grad=d['grad'],it=d['it'])
                if d['hit'] or a['f']>S+2e-13 or a['Wcol']>W+2e-14:
                    q=M.power(col,explicit=M.N<=1024)
                    np.savez(path+f'_candidate{t}_{phase}.npz',A=B,X=Z,**record,**z)
                    print('CANDIDATE',tag,t,phase,z,q,flush=True)
                    cases+=1
                    assert a['f']<S+1e-10 and q['W']<W+1e-10,'inspect possible hit'
                if z['m0']>1e-4:
                    ratio=(S-z['f'])/z['m0']
                    if ratio<wratio:
                        wratio=ratio;ratio_out=dict(A=B,X=Z,**record,**z)
                if z['m0']>=.01 and z['f']>bestfail:
                    bestfail=z['f'];fail_out=dict(A=B,X=Z,**record,**z)
                return z,B,Z
            if (t//32+t)%4==0:
                b=(t//4)%8
                if b<4:
                    lam=[.03,.08,.15,.24][b];rho=goal=0.
                else:
                    lam=0.;rho=6.;goal=[.03,.085,.17,.25][b-4]
                A,X,d,_=cay(A,X,120,lam,rho,goal,hit=S+1e-11)
                zz,_,_=evaluate(A,X,d,'tilt');pre+=1
                record.update(tilt_f=zz['f'],tilt_m0=zz['m0'],lam=lam,rho=rho,goal=goal)
                A,X=qr(A),normalized(X)
            A,X,d,gr=cay(A,X,steps,hit=S+1e-11)
            z,B,Z=evaluate(A,X,d,'final')
            peak=max(peak,d['best'])
            if z['m0']>=.01:pos+=1
            if z['f']>best:
                best=z['f'];out=dict(A=B,X=Z,**record,**z)
            print(json.dumps({**record,**z}),file=log,flush=True)
            if t%256==255:print(tag,'trials',t+1,'f',format(best,'.16g'),'minratio',format(wratio,'.10g'),'elapsed',round(time.monotonic()-st,2),flush=True)
    np.savez(path+'.npz',**out)
    if ratio_out:np.savez(path+'_ratio.npz',**ratio_out)
    if fail_out:np.savez(path+'_positive.npz',**fail_out)
    print('DONE',tag,'count',tr,'steps',steps,'f',format(best,'.16g'),'delta',format(best-S,'+.3g'),
          'raw_peak',format(peak-S,'+.3g'),'tilt_count',pre,'m0>=.01 final',pos,'maxpositive',format(bestfail,'.14g'),
          'minratio',format(wratio,'.12g'),'checks',cases,'scoreerr',format(worst,'.4g'),'sec',round(time.monotonic()-st,3),flush=True)
if __name__=='__main__':batch(*map(int,sys.argv[1:]))
