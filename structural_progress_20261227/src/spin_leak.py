"""Full-column projection on the physical side. No dimension parameter."""
from spin_relax import *
import sys
J8=Y
R5=kron(np.eye(4),Y)
M5=sum(kron(*([I]*i+[np.array([[0.,1.],[0.,0.]])]+[I]*(4-i))) for i in range(5))
def subspace5(h):
    ind=[v for v in range(32) if v.bit_count()==h]
    z=np.eye(32)[:,ind];return z@la.null_space(M5@z,rcond=1.e-9)
def chain5(h):
    v=subspace5(h);ell=5-2*h
    ans=[v]
    for t in range(1,ell+1):ans.append(M5.T@ans[-1]/np.sqrt(t*(ell-t+1)))
    return ans
T5=[chain5(h) for h in (0,1,2)]
def partial(B):return B.reshape(2,32,2,32).trace(axis1=0,axis2=2)
def sym6(j,extra):
    z=[restrict(j,t,extra@W.T) for t in [-1,1]]
    return np.column_stack(z)
u0=np.vstack([kill,p])
base=[chain(sym6(j,u0),j) for j in range(4)]
big6=[sym6(j,kill) for j in range(4)]
n0=sum(len(t[0].T)*(len(t[0].T)+1)//2 for t in base)
sub=[(k,i,j) for k,U in enumerate(base) for i,j in combinations_with_replacement(range(U[0].shape[1]),2)]
assert len(sub)==n0
def delta(x):
    D=[np.zeros((len(u[0].T),)*2) for u in base]
    for h,(k,i,j) in zip(x,sub):
        D[k][i,j]=D[k][j,i]=h
    return sum(a@q@a.T for q,z in zip(D,base) for a in z)
def data(x,flat=False,debug=False):
    mm,H,Q=expand(x[:nv])
    mats,L,f=program(x[:nv])
    B=W@H@W.T;C=W@Q@R@W.T
    rho=Y@(p@H).reshape(8,8)@Y.T
    if not flat:
        for sign,k0 in [(1,0),(-1,1)]:
            m=(B+sign*C)/2
            z=delta(x[nv+k0*n0:nv+(k0+1)*n0])
            A=m+z
            for et in [-1,1]:
                X=A+et*(m@F)
                for j,zz in enumerate(base):
                    # p is supported at j=0 with F parity -1 after spin flip.
                    u=big6[j] if (et<0 and sign>0) else zz[0]
                    mats.append(u.T@X@u)
            if k0==0:Bnew=A
            else:Bnew+=A
    else:Bnew=B
    leak=np.kron(np.eye(4),rho)-partial(Bnew)
    if debug:print('comm5',np.linalg.norm(M5@leak-leak@M5),'mineig',np.linalg.eigvalsh(leak)[0])
    for y in T5:mats.append(y[0].T@leak@y[0])
    if debug:
        print('physical',phys(H,Q),'m0',p@H@b/2-b@Q@b/8,'negative',min(np.linalg.eigvalsh(t)[0] for t in mats))
        print('Tr H and B',np.trace(H),np.trace(Bnew),'asym',np.linalg.norm(Bnew-F@Bnew@F))
    return mats,L,f
def solveleak(flat):
    n=nv if flat else nv+2*n0
    print('type',flat,'n',n,'nk',n0,'5',[(u[0].shape,len(u)) for u in T5],flush=True)
    mm,L,f=zip(*(data(v,flat) for v in np.eye(n)))
    A=np.array([np.concatenate(([L[i]],*[-pack(z) for z in mm[i]])) for i in range(n)]).T
    A[abs(A)<1e-11]=0
    bb=np.zeros(len(A));bb[0]=1
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(U)) for U in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=5e-10;ss.max_iter=150
    prob=cb.DefaultSolver(sp.csc_matrix((n,n)),-np.array(f),sp.csc_matrix(A),bb,cs,ss)
    sol=prob.solve();x=np.array(sol.x)
    print('status',sol.status,sol.iterations,-sol.obj_val,sol.z[0],'gap',sol.z[0]-S,flush=True)
    data(x,flat,True)
    np.savez('checks/spin_leak_'+str(int(flat))+'.npz',x=x,dual=sol.z)
def samples():
    from adversary import rand,qr
    rng=np.random.default_rng(75355)
    err=0
    for k in (1,2,3,7,8):
        for j in range(4):
            n=16;p0=n//4
            x=rng.uniform(.1,1,k);x/=np.linalg.norm(x)
            A=qr(rand(rng,(n,2*k),j%2))
            H,Q=sample(A,x)
            Z=A.reshape(4,p0,2,k).transpose(2,0,1,3)[::-1].copy()
            Z[1]*=-1
            Z=Z.reshape(8,p0,k)
            E=(Z.conj().transpose(0,2,1)[:,None]@Z[None,:]).reshape(64,k,k)
            B=0
            for et in (1,-1):
                U=(E.real if et>0 else E.imag)*x
                h=U.reshape(64,-1);q0=h@h.T;B+=q0
                G0=(H+et*Q)@F/2
                for z in [q0-G0,q0+G0]:
                    err=max(err,-np.linalg.eigvalsh(z)[0])
                assert np.linalg.norm((q0-(H+et*Q)/2)@p)<1e-10
            leak=np.kron(np.eye(4),(p@H).reshape(8,8))-partial(B)
            G1=np.eye(n)-A@A.conj().T
            lu=np.zeros((32,32))
            for i,v in enumerate(x):
                t=np.kron(np.eye(4),Z[:,:,i].T)
                lu+=v*v*(t.conj().T@G1@t).real
            err=max(err,abs(leak-lu).max(),-np.linalg.eigvalsh(leak)[0])
    print('20 real/complex Choi leakage checks maxerr',err,flush=True)
    assert err<1e-10
if __name__=='__main__':
    samples()
    for s0 in (sys.argv[1:] or ['1','0']):solveleak(bool(int(s0)))

