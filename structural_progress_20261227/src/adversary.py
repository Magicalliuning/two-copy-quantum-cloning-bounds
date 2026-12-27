"""Mixed-objective-only adversarial search over O/U x complex/real symmetric X.
Uses a singlet complement and a joint quasi-Newton update. Re-evaluate with
physical Bell tests before interpreting a candidate. Does not use search_gen.c.
"""
import os,sys,time,json,math
from pathlib import Path
import numpy as np
from numpy.linalg import norm
from collections import deque
S=5.19704249929008694225;G=4/(S-1)
def dot(a,b): return np.vdot(a,b).real
def qr(A):
    Q,R=np.linalg.qr(A)
    d=R.diagonal()
    return Q*(d/np.abs(d))
def rand(rng,sz,ic):
    a=rng.standard_normal(sz)
    if ic:a=(a+1j*rng.standard_normal(sz))*.7071067811865476
    return a
def normalized(X):
    X=(X+X.T)*.5
    return X/norm(X)
def signed_swap_rows(A,neg=0):
    p=A.shape[0]//4
    B=A.reshape(2,2,p,-1).swapaxes(0,1).reshape(A.shape).copy()
    if neg:B.reshape(4,p,-1)[:,:neg]*=-1
    return B
def joint(A,X,neg=0,g=G,der=True):
    """k<=m. A is an n x (2 k) isometry. X=X^T, Frobenius norm 1."""
    n,k=A.shape[0],X.shape[0];m=n//2
    SA=signed_swap_rows(A,neg)
    R=(A.conj().T@SA).reshape(2,k,2,k).swapaxes(1,2)
    K=(A[:m,:k]+A[m:,k:])*.5
    Y=(R@X@R.conj()).sum(axis=(0,1))
    KX=K@X
    r=dot(X,Y);v=dot(KX,KX)
    f=r+4*g*v
    if not der:return f,r,v
    Z=K.conj().T@KX
    GX=Y+Y.T+4*g*(Z+Z.T)-2*f*X
    T=(X@R.swapaxes(-2,-1)@X.conj().T).swapaxes(1,2).reshape(2*k,2*k)
    Agrad=4*(SA@T)
    extra=4*g*(KX@X.conj().T)
    Agrad[:m,:k]+=extra; Agrad[m:,k:]+=extra
    P=Agrad@A.conj().T
    W=.5*(P-P.conj().T)
    return f,r,v,np.concatenate([W.ravel(),GX.ravel()])
def move(A,X,P,h):
    n=A.shape[0];W=P[:n*n].reshape(n,n)
    Y=X+h*P[n*n:].reshape(X.shape)
    return qr(A+h*(W@A)), normalized(Y)
def optimize(A,X,neg=0,iters=210,g=G,tol=1.5e-8):
    A=qr(A);X=normalized(X);n=len(A)
    f,r,v,grad=joint(A,X,neg,g)
    mem=deque(maxlen=9);alpha=.16
    residue=norm(grad)
    for it in range(iters):
        if residue<tol: break
        p=grad.copy(); coeffs=[]
        for t,y,rho in reversed(mem):
            a=dot(t,p)*rho; p-=a*y; coeffs.append(a)
        p*=alpha
        for (t,y,rho),a in zip(mem,reversed(coeffs)):
            p+=(a-rho*dot(y,p))*t
        p[n*n:]-=dot(p[n*n:],X)*X.ravel()
        slope=dot(p,grad)
        if slope<=0:
            p=.12*grad; slope=dot(p,grad);mem.clear()
        h=1.
        for ls in range(14):
            B,Y=move(A,X,p,h)
            fn,rn,vn,gn=joint(B,Y,neg,g)
            if fn>=f+1e-4*h*slope-1.8e-15:break
            h*=.5
        else:break
        t=h*p;y=grad-gn;sy=dot(t,y)
        if sy>1e-20 and sy>1e-7*norm(t)*norm(y):
            mem.append((t,y,1/sy)); alpha=min(.8,max(.015,sy/dot(y,y)))
        A,X,f,r,v,grad=B,Y,fn,rn,vn,gn
        residue=norm(grad)
    return A,X,dict(f=float(f),r=float(r),v=float(v),grad=float(residue),it=it+1)
def complete(A,X):
    m=len(A)//2;k=len(X)
    if m==k:return A,X
    Q=np.linalg.qr(A,mode='complete')[0][:,2*k:]
    B=np.hstack([A[:,:k],Q[:,:m-k],A[:,k:],Q[:,m-k:]])
    return B,np.pad(X,((0,m-k),(0,m-k)))
def cubic(m,copies=1):
    p=m//2;n=2*m
    A=np.eye(n);X=np.zeros((m,m)); perm=[0,5,1,3,4,2,6,7]
    for j in range(copies):
        idx=np.array([m*i+p*b+2*j+e for i in (0,1) for b in (0,1) for e in (0,1)])
        A[:,idx]=np.eye(n)[:,idx[perm]]
        X[idx[0],idx[0]]=X[idx[3],idx[3]]=1
        X[idx[1],idx[1]]=2/S
    return A,normalized(X)
def start(m,ic,rng,t):
    p=m//2;n=2*m
    mode=t%10
    k=m
    if mode<=1:
        A=qr(rand(rng,(n,n),ic));X=normalized(rand(rng,(m,m),ic))
        tag='haar'
    elif mode==2:
        amp=10**rng.uniform(-1.5,.2)
        A=qr(np.eye(n)+amp*rand(rng,(n,n),ic)/np.sqrt(n))
        X=normalized(rand(rng,(m,m),ic)); tag='identity'
    elif mode in (3,4):
        copies=1 if mode==3 else max(1,p//2)
        A,X=cubic(m,copies)
        if mode==4:
            for j in range(copies):
                l=[2*j,2*j+1,p+2*j+1]
                X[l,l]*=rng.choice([-1.,1.])
        amp=10**rng.uniform(-2.5,.1)
        A=qr(A+amp*rand(rng,(n,n),ic)/np.sqrt(n))
        X=normalized(X+amp*rand(rng,X.shape,ic)/m)
        tag='cubic' if mode==3 else 'multiplicity'
    elif mode in (5,6):
        # Optimize a low-rank isometry inside a large private space.
        k=min(m,3 if mode==5 else int(rng.integers(4,max(5,min(m,10)+1))))
        A=qr(rand(rng,(n,2*k),ic));X=normalized(rand(rng,(k,k),ic));tag='active'
    elif mode==7:
        A=qr(np.eye(n)[:,rng.permutation(n)]*rng.choice([-1.,1.],n)+.08*rand(rng,(n,n),ic)/np.sqrt(n))
        X=normalized(rand(rng,(m,m),ic));tag='signed'
    elif mode==8:
        # Split the two output swap subspaces; vary which input directions couple to the singlet.
        D=np.zeros((n,n));D[:p,:p]=D[3*p:,3*p:]=np.eye(p)
        D[p:3*p,p:3*p]=np.kron(np.array([[1,1],[1,-1]])/np.sqrt(2),np.eye(p))
        Q=qr(rand(rng,(n,n),ic))
        A=D@Q
        X=normalized(np.diag(rng.choice([-1.,1.],size=m))+rand(rng,(m,m),ic)/m)
        tag='flat'
    else:
        # Randomize the unused completion of a cubic equality block, then couple back.
        A,X=cubic(m)
        active=[0,1,p+1];unused=np.setdiff1d(np.arange(n),active+[i+m for i in active])
        A=A.astype(complex if ic else float)
        A[:,unused]=A[:,unused]@qr(rand(rng,(len(unused),len(unused)),ic))
        amp=10**rng.uniform(-2.5,-.25)
        A=qr(A+amp*rand(rng,(n,n),ic)/np.sqrt(n))
        X=normalized(X+amp*rand(rng,X.shape,ic)/m); tag='completion'
    return A,X,tag
def selftest():
    from full_space import Full,solve_sym,swap_rows
    rng=np.random.default_rng(77702)
    maxfd=maxr=maxv=maxre=0.
    for ic in [0,1]:
        for m in [4,6,12,24]:
            for neg in [0,1]:
                for k in [3,m]:
                    n=2*m
                    A=qr(rand(rng,(n,2*k),ic));X=normalized(rand(rng,(k,k),ic))
                    f,r,v,gr=joint(A,X,neg)
                    for pure in [0,1,2]:
                        W=rand(rng,(n,n),ic);W=W-W.conj().T
                        H=normalized(rand(rng,(k,k),ic));H-=dot(H,X)*X
                        P=np.concatenate([W.ravel()/norm(W) if pure!=1 else 0*W.ravel(),H.ravel() if pure!=0 else 0*H.ravel()])
                        eps=1e-5
                        fd=(joint(*move(A,X,P,eps),neg,der=False)[0]-joint(*move(A,X,P,-eps),neg,der=False)[0])/(2*eps)
                        an=dot(gr,P)
                        maxfd=max(maxfd,abs(fd-an))
                        assert abs(fd-an)<5e-8,(fd,an,pure,m,ic,k)
                    B,Z=complete(A,X);C=swap_rows(n,neg)@B
                    met,_=Full((B,C,C,B)).metrics(Z,Z)
                    maxr=max(maxr,abs(met['r']-r));maxv=max(maxv,abs(met['v']-v))
                    if ic and not neg:
                        def realify(M):
                            return np.stack([np.stack([M.real,-M.imag],axis=-1),np.stack([M.imag,M.real],axis=-1)],axis=1).reshape(2*len(M),-1)
                        D=realify(B); Y=realify(Z)*np.tile([1,-1],m)/np.sqrt(2)
                        maxre=max(maxre,abs(joint(D,Y,der=False)[0]-f))
    assert max(maxr,maxv,maxre)<1e-12
    print('random real/complex 32 cases 96 directional differences max_abs=',maxfd,'full r,v errors',maxr,maxv,'realification',maxre,flush=True)
    for m in [4,8,16,24]:
        A,X=cubic(m,m//4);f,r,v,gr=joint(A,X)
        print('exact-block m',m,'f',f,'gradient',norm(gr),flush=True)
        assert abs(f-S)<2e-14 and norm(gr)<1e-12
    for ic in (0,1):
        best=-1
        for t in range(10+ic):
            if t==10:
                print('complex n_neg=1 ten blind best',best,flush=True)
                A=qr(br+.005*rand(rng,(8,8),1))
                X=normalized(zr+.005*rand(rng,(4,4),1))
            else:
                A,X,tag=start(4,ic,rng,t)
            A,X,d=optimize(A,X,1,240)
            if d['f']>best:
                best=d['f']; B0,Z0=complete(A,X)
            if d['f']>S+1e-10:
                B,Z=complete(A,X); C=swap_rows(8,1)@B;model=Full((B,C,C,B))
                a,col=model.metrics(Z,Z)
                b=model.power(col,explicit=True)
                print('positive trial',t,'complex',ic,'f',d['f'],'independent',a['f'],'true W',b['W'],'res',b['res'],flush=True)
                assert abs(a['f']-d['f'])<1e-10 and b['W']<(4+S)/16
        if not ic:br,zr=B0,Z0
        print('n_neg=1 positive control, complex=',ic,'best',best,flush=True)
        assert best>S+.001
def batch(m,ic,count,its,seed,prefix):
    st=time.monotonic();rng=np.random.default_rng(seed)
    tag0=f'{prefix}_{"C" if ic else "R"}{m:02d}_{seed}'
    best=-10.;out=Path('data'); here=out/(tag0+'.jsonl')
    with here.open('x') as log:
        for t in range(count):
            A,X,tag=start(m,ic,rng,t)
            if t%20 in [8,17]:
                # Follow a nearby objective branch, always finish at the exact mixed objective.
                A,X,_=optimize(A,X,iters=48,g=G*(.75 if t%20==8 else 1.3))
                tag+='_continuation'
            A,X,d=optimize(A,X,iters=its)
            assert np.isfinite(d['f'])
            d.update(m=m,ic=ic,seed=seed,t=t,tag=tag,k=len(X))
            if d['f']>best or d['f']>S+1e-10:
                B,Z=complete(A,X)
                unit=norm(B.conj().T@B-np.eye(len(B)))
                assert unit<1e-10 and norm(Z-Z.T)<1e-10 and abs(norm(Z)-1)<1e-10
                if d['f']>best:
                    best=d['f'];b=dict(d);bestA=B;bestX=Z
                if d['f']>S+1e-10:
                    np.savez(out/(tag0+f'_candidate{t}.npz'),A=B,X=Z,**d)
                    print('CANDIDATE',d,flush=True)
            print(json.dumps(d),file=log,flush=True)
        np.savez(out/(tag0+'.npz'),A=bestA,X=bestX,**b)
    print(tag0,'count',count,'iters',its,'best',format(best,'.16g'),'delta',format(best-S,'+.4g'),'tag',b['tag'],'sec',round(time.monotonic()-st,3),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':selftest()
    else:batch(*map(int,sys.argv[1:6]),sys.argv[6])
