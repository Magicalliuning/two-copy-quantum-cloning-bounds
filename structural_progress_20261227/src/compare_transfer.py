"""Compare the two fidelity maxima by alternating polar alignments.
For diagnosis only; neither a bound nor a certificate."""
from transfer_check import *
from compression_attack import proj
from adversary import cubic
def pair_opt(P,x,rng,rounds=150):
    n=len(P);D=kron(np.diag(x))/np.sqrt(2)
    ps=[powers(p0) for p0 in [P,tv(P)]]
    Z=[qr(rand(rng,(n,n),1))@D/2 for _ in (0,1)]
    last=0.
    for it in range(rounds):
        aa=[];bb=[]
        for i,(u0,u1) in enumerate(ps):
            L,d,R=np.linalg.svd(Z[1-i]@D@u0,full_matrices=False);mi=L@R@u0
            L,d,R=np.linalg.svd(np.vstack([Z[i],Z[1-i]/np.sqrt(2)])@D@u1,full_matrices=False)
            TT,pl=np.split(L@R@u1,2)
            aa.append(TT);bb.append((pl+mi)/np.sqrt(2))
        Z=[(aa[i]+bb[1-i])@D/2 for i in (0,1)]
        v0=sum(norm(z)**2 for z in Z)
        assert v0+1.e-11>=last
        if v0-last<1e-13:break
        last=v0
    return v0,it+1
def sample_problem(k,mode,rng):
    x=rng.uniform(.02,1,k);x/=norm(x)
    if mode==0:P=proj(rng,2*k,rng.integers(1,2*k),1)
    elif mode==1:
        m=rand(rng,(2*k,2*k),1)
        P=selfadj(m);P=(P+J(P))/2
        l=np.linalg.eigvalsh(P)
        P=(P-l.min()*np.eye(2*k))/(l.max()-l.min())
    elif mode==2:
        # Partial-transpose symmetric projectors, independent axes on residual blocks.
        n=2*k;P=np.zeros((n,n),complex)
        for i in range(0,k-1,2):
            Q=qr(rand(rng,(2,2),1))
            for z in range(2):
                v0=np.zeros(k);v0[i:i+2]=qr(rand(rng,(2,2),0))[:,0]
                w=np.kron(Q[:,z],v0)
                P+=np.outer(w,w.conj())
        T=kron(qr(rand(rng,(k,k),0)));P=T.T@P@T
    elif mode==3:
        A,_=cubic(4);P0=sing(A)
        if k==3:
            ind=[0,1,3,4,5,7];P0=P0[np.ix_(ind,ind)]
        else:
            a=np.zeros((2*k,2*k),complex);j=np.r_[np.arange(4),k+np.arange(4)]
            a[np.ix_(j,j)]=P0;P0=a
        rho=10**rng.uniform(-3,-.5)
        Q=qr(np.eye(2*k)+rho*rand(rng,(2*k,2*k),1))
        P=Q.conj().T@P0@Q
        x=rho*x;x[0]=1;x[1]=2/S;x[2 if k==3 else 3]=1;x=x/norm(x)
    elif mode==4:
        # Exact perfect-transfer C with generic physical residual channel.
        B=qr(rand(rng,(4*k,k),1))
        P=sing(kron(B))
    return P,x
if __name__=='__main__':
    rng=np.random.default_rng(3030992)
    for mode in range(5):
        out=[]
        for k in [3,4,5,6]:
            for j in range(10):
                P,x=sample_problem(k,mode,rng)
                U,v0=maximize_v(P,np.diag(x),rng,rounds=200,tol=1e-13)
                vc,it=pair_opt(P,x,rng,rounds=200)
                D=kron(np.diag(np.sqrt(x)));h=norm(D@(P-J(P))@D)**2/2
                f0=joint(U,np.diag(x),der=False)[0]
                crit=G*(v0-vc)-h
                out.append([crit,h,v0,vc,f0,it])
        y=np.array(out)
        print('mode',mode,'max crit',y[:,0].max(),'min',y[:,0].min(),'positive',sum(y[:,0]>1.e-6),'best f',y[:,4].max(),'row',y[y[:,0].argmax()],flush=True)

