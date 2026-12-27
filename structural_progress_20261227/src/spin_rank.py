"""Fixed-rank support estimate by contraction of three physical arrays.
The extra array uses traces of the residual matrices. It imposes positivity
on the symmetric traceless and alternating residual tensors separately.
"""
from spin_relax import *
import sys
rest=[u for u in raw if u[1]==1]
ti=[(h,i,j) for h,(d,et,r0) in enumerate(rest) for i,j in combinations_with_replacement(range(d),2)]
def rawg(H,Q,T,k):
    h=2/k
    return [H+Q@F-h*T,shape(H),shape(Q),
        shape(F@(T+H)-h*Q),shape(F@(T-H)),shape(T+F@Q-h*H),shape(T-F@Q)]
def checkg():
    from adversary import qr,rand
    rng=np.random.default_rng(336001)
    for n in range(1,7):
        for j in range(4):
            k=n;x=rng.uniform(.2,1,k);x=x/np.linalg.norm(x)
            A=qr(rand(rng,(20,2*n),j%2))
            H,Q=sample(A,x)
            Z=A.reshape(4,5,2,k).transpose(2,0,1,3)[::-1].copy()*np.sqrt(x)
            Z[1]*=-1
            Z=Z.reshape(8,5,k)
            E=(Z.conj().transpose(0,2,1)[:,None]@Z[None,:]).reshape(64,k,k)
            v=np.trace(E,axis1=1,axis2=2)
            T=np.outer(v.conj(),v).real
            for U in rawg(H,Q,T,k):
                assert abs(U-U.T).max()<1e-11 and np.linalg.eigvalsh(U)[0]>-1e-11
    print('PASS 24 physical traces and all residual inequalities')
def expand3(x):
    m,H,Q=expand(x[:nv])
    v=[np.zeros((d,d)) for d,_,__ in rest]
    for a,(l,i,j) in zip(x[nv:],ti):v[l][i,j]=v[l][j,i]=a
    T=sum(A@M@A.T for m0,(_,_,U) in zip(v,rest) for A in U for M in [m0])
    return m+v,H,Q,W.T@T@W
fulltest=[r for r in test]
def programrank(x,k,ratio,log=False):
    m,H,Q,T=expand3(x)
    for j,U in enumerate(rawg(H,Q,T,k)):
        if j in (0,1,5,6):U=W@U@W.T
        if log:
            print(j,'comm',np.linalg.norm(F@U-U@F),np.linalg.norm(M@U-U@M),'mineig',np.linalg.eigvalsh(U)[0])
        # Use only the support orthogonal to the three trace constraints for j=0.
        base=[u[2][0] for u in rest] if j==0 else fulltest
        m.extend([a.T@U@a for a in base])
    t=p@H@p;q=p@T@p
    m.append(np.array([[q-(1+2*ratio/(1+ratio**2))*t]]))
    if k==2 and ratio>0:
        a=ratio/(1+ratio)
        m.extend([(p@(H-a*T)).reshape(8,8),(p@((1-a)*T-H)).reshape(8,8)])
    f,r,v,n=phys(H,Q)
    if log:print('result',k,ratio,'f',f,'r',r,'v',v,'sqtrace',q,'m0',2*(v-b@Q@b/16),flush=True)
    return m,t,f
def solve3(k,ratio,store=False):
    N=nv+len(ti)
    mm,L,f=zip(*(programrank(v,k,ratio) for v in np.eye(N)))
    A=np.array([np.concatenate(([L[i]],*[-pack(z) for z in mm[i]])) for i in range(N)]).T
    bb=np.zeros(len(A));bb[0]=1
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(U)) for U in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-9;ss.max_iter=200
    prob=cb.DefaultSolver(sp.csc_matrix((N,N)),-np.array(f),sp.csc_matrix(A),bb,cs,ss)
    sol=prob.solve();x=np.array(sol.x)
    print('status',sol.status,sol.iterations,-sol.obj_val,sol.z[0],flush=True)
    yy=programrank(x,k,ratio,True)[0]
    if store:np.savez(f"checks/rank_psd_{k}_{ratio}.npz",dual=sol.z,x=x)
if __name__=='__main__':
    checkg()
    for k,r in ((2,.24096),(2,0.),(3,0.),(4,0.),(8,0.),(1,0.)):
        solve3(k,r,True)
