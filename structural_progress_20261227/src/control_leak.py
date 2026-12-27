"""The control-axis three-output Gram formulation with both range projections."""
from controls_psd import *
import scipy.linalg as la
I3=np.eye(3)
flip=np.eye(9).reshape(3,3,9).transpose(1,0,2).reshape(9,9)
sgn=np.diag(np.repeat([1.,-1.,-1.],3))
t=D+P+N;tm=D-P-N
L0=np.vstack([C,Z])
LG=la.null_space(t[None,:]).T
idx=[(a,i,j) for a in range(2) for i,j in combinations_with_replacement(range(8),2)]
def full(x,trace=False):
    m,n,f=build(x[:nvar])
    U=pin(B,m[0])+pin(Z,m[1])
    V=pin(C,m[2])+pin(Z,m[3])
    R=[np.zeros((8,8)) for _ in range(2)]
    for val,(a,i,j) in zip(x[nvar:],idx):R[a][i,j]=R[a][j,i]=val
    bu=U+pin(LG,R[0]);bv=V+pin(L0,R[1])
    m.extend([LG@(bu-U@flip)@LG.T,bu+U@flip,L0@(bv-V@flip)@L0.T,L0@(bv+V@flip)@L0.T])
    leakage=np.kron(I3,(t@U).reshape(3,3))-bu-sgn@bv@sgn
    m.append(leakage)
    if trace:
        print('output',n,f,'extra',f-S,'leak',np.linalg.eigvalsh(leakage),flush=True)
        print('min',min(np.linalg.eigvalsh(x)[0] for x in m),'mats',flush=True)
        for j in range(4):print(m[j])
    return m,n,f
def pin(B,M):return B.T@M@B
def samplecheck():
    from adversary import qr,rand
    rng=np.random.default_rng(73223);err=0
    for j in range(30):
        k=1+j%6;p=3
        x=rng.uniform(.1,1,k);x=x/np.linalg.norm(x)
        A=qr(rand(rng,(3*p,k),j%2)).reshape(3,p,k)
        B0=qr(rand(rng,(3*p,k),j%2)).reshape(3,p,k)
        T0=np.stack([A[0],B0[1],B0[2]])
        T1=np.stack([B0[0],A[1],A[2]])
        E=[]
        for q0 in (T0,T1):
            E.append((q0.conj().transpose(0,2,1)[:,None]@q0[None,:]).reshape(9,k,k))
        P0,P1=[(E[0]+a*E[1])/2**.5 for a in [1,-1]]
        G0=[];G1=[]
        for H in [P0,P1]:
            Z0=(np.sqrt(x)[:,None]*H*np.sqrt(x)).reshape(9,-1);V0=(H*x).reshape(9,-1)
            g0=(Z0.conj()@Z0.T).real;g1=(V0.conj()@V0.T).real
            G0.append(g0);G1.append(g1)
            for sign in (1,-1):err=max(err,-np.linalg.eigvalsh(g1+sign*g0@flip)[0])
        U,V=G0;bu,bv=G1
        M=np.kron(I3,(t@U).reshape(3,3))-bu-sgn@bv@sgn
        err=max(err,-np.linalg.eigvalsh(M)[0],np.linalg.norm((bu-U)@t),np.linalg.norm(bv@tm))
        val=0
        for T3,q0,qq in [(A,T0,T1),(B0,T1,T0)]:
            Q0=T3.reshape(3*p,k)
            P2=np.eye(3*p)-Q0@Q0.conj().T
            for g in range(k):
                C0=la.block_diag(q0[:,:,g].T,qq[:,:,g].T,qq[:,:,g].T)
                val+=x[g]**2*(C0.conj().T@P2@C0).real
        err=max(err,np.linalg.norm(M-val))
    print('30 physical controls max error',err,flush=True)
    assert err<1.e-10
def launch():
    n=nvar+len(idx)
    mm,L,f=zip(*(full(v) for v in np.eye(n)))
    A=np.array([np.concatenate(([L[i]],*[-pack(W) for W in mm[i]])) for i in range(n)]).T
    b=np.zeros(len(A));b[0]=2
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(W)) for W in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-11;ss.max_iter=200
    A[abs(A)<1e-11]=0
    solver=cb.DefaultSolver(sp.csc_matrix((n,n)),-np.array(f),sp.csc_matrix(A),b,cs,ss)
    sol=solver.solve();x=np.array(sol.x);mats,l,r=full(x,True)
    print(sol.status,'it',sol.iterations,'l',l,'r',r,'delta',r-S,'dual',2*sol.z[0],flush=True)
    z=np.array(sol.z[1:]);t0=0;out={}
    for a,M in enumerate(mats):
        u,v=np.tril_indices(len(M));V=np.zeros_like(M)
        V[u,v]=V[v,u]=z[t0:t0+len(u)]/np.where(u==v,1.,np.sqrt(2))
        t0+=len(u);out[f"p{a}"]=M;out[f"q{a}"]=V
    np.savez('checks/control_leak.npz',x=x,**out)
if __name__=='__main__':
    np.set_printoptions(linewidth=180,suppress=True)
    samplecheck();launch()

