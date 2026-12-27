"""Adversarial fractional-objective continuation on a positive-m0 branch.
All trial gates receive a QR and physical Bell rescoring. Preserve and verify
any apparent unsigned hit before further exploration. Starts in disjoint files.
"""
from cayley_batch import *
from basin_audit import tak
def attach(rng,k,m,ic,angle=0):
    p=m//2;n=2*m
    A=np.eye(n,dtype=complex if ic else float);X=np.zeros((m,m),dtype=A.dtype)
    for j in range(0,m-3,4):
        ix=np.array([r*p+i+j//2 for r in range(4) for i in range(2)])
        ia=ix[:4]
        U,Q=cubic(4)
        if j and angle:
            B=qr(rand(rng,(2,2),ic))
            U=np.kron(np.kron(B,B),np.eye(2))@U@np.kron(B.conj().T,np.eye(4))
        A[np.ix_(ix,ix)]=U
        X[np.ix_(ia,ia)]=Q*(1. if k%2==0 else rng.uniform(.7,1.25))
    return A,normalized(X)
def seed(rng,m,ic,t):
    if t<2:
        p=sorted(glob('data/cayley_'+('C' if ic else 'R')+f'{m:02d}_281*_ratio.npz'))[0]
        z=np.load(p)
        return z['A'],z['X'],'native_ratio'
    if t%5==2:
        return init(m,ic,rng,int(rng.integers(0,32)))
    if t%5==3 and m>=8:
        p=m//2;w=4
        z=np.load('data/cayley_R08_281016_ratio.npz')
        ix=np.array([i*p+j for i in range(4) for j in range(w)])
        A=np.eye(2*m,dtype=complex if ic else float)
        X=np.zeros((m,m),dtype=A.dtype)
        A[np.ix_(ix,ix)]=z['A'];X[np.ix_(ix[:8],ix[:8])]=z['X']
        tag='released_pair'
    else:
        A,X=attach(rng,t,m,ic,1)
        tag='equal_weights' if t%2==0 else 'unequal_weights'
    h=10**rng.uniform(-2.6,-.7)
    return qr(A+h*rand(rng,A.shape,ic)/np.sqrt(2*m)),normalized(X+h*rand(rng,X.shape,ic)/m),tag
def run(m,ic,count,sd):
    rng=np.random.default_rng(sd);kind='C' if ic else 'R'
    tag=f'data/path_{kind}{m:02d}_{sd}'
    min_r=1.e3;min_out=None;trigger=0;st=time.monotonic();nrow=0
    with open(tag+'.jsonl','x') as fh:
        def trial(A,X,it,la,rho,goal,phase):
            nonlocal min_r,min_out,trigger,nrow
            A,X,d,_=cay(qr(A),normalized(X),it,la,rho,goal,tol=1.e-9,hit=S+1e-11)
            B,Y,model,a,col,z=prepare(A,X,d)
            ratio=(S-a['f'])/z[3] if z[3]>1e-6 else None
            row=dict(t=t,phase=phase,m=m,ic=ic,seed=sd,start=who,iter=d['it'],grad=d['grad'],lam=la,rho=rho,goal=goal,
                     f=float(a['f']),r=float(a['r']),v=float(a['v']),Wcol=float(a['Wcol']),m0=float(z[3]),ratio=ratio)
            print(json.dumps(row,default=float),file=fh,flush=True);nrow+=1
            if d['hit'] or a['f']>S+2e-13 or a['Wcol']>W+2e-14:
                trigger+=1;name=tag+f'_hit{trigger}.npz'
                np.savez(name,A=B,X=Y,**row)
                q=model.power(col,explicit=model.N<=1024)
                print('CANDIDATE',name,row,q,flush=True)
                assert a['f']<S+1e-10 and q['W']<W+1.e-10
            if ratio is not None and ratio<min_r:
                min_r=ratio;min_out=dict(A=B,X=Y,**row)
            return B,Y,row
        for t in range(count):
            A,X,who=seed(rng,m,ic,t)
            goal=[.027,.048,.013,.08,.11,.055,.03,.16][t%8]
            A,X,row=trial(A,X,480,.04,6.,goal,'fixed')
            prev=.045
            for step in range(4):
                if row['ratio'] is None:break
                la=float(np.clip(row['ratio'],.0,.12))
                A,X,row=trial(A,X,460,la,0.,0.,'ratio'+str(step))
                if row['m0']<1e-5 or (abs(la-prev)<2.e-8 and step>0):break
                prev=la
            A,X,row=trial(A,X,360,0.,0.,0.,'release')
            if t%8==7:print('progress',tag,t+1,'min',min_r,'sec',round(time.monotonic()-st,2),flush=True)
    assert min_out is not None
    np.savez(tag+'.npz',**min_out)
    print('DONE',tag,'starts',count,'checks',nrow,'min_ratio',format(min_r,'.12g'),'f',format(min_out['f'],'.15g'),
          'm0',format(min_out['m0'],'.11g'),'trigger',trigger,'elapsed',round(time.monotonic()-st,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

