"""Unrestricted partition into a pair of control fidelities and a residual term.
Numerical test against gate contractions and an explicit auxiliary pair of isometries."""
from reduced import *
from dense_checks import family
spin=np.array([[0.,1.],[-1.,0.]])
def root(X):
    w,U=np.linalg.eigh(selfadj(X))
    assert w.min()>-1.e-10
    return (U*np.sqrt(np.maximum(w,0)))@U.conj().T
def fid(A,B):
    return np.linalg.svd(root(A)@root(B),compute_uv=False).sum()
def tv(P):
    J=np.kron(spin,np.eye(len(P)//2))
    return J@P.conj()@J.T
def J(P):
    n=len(P)//2
    return P.reshape(2,n,2,n).swapaxes(1,3).reshape(2*n,2*n)
def pair_test(P,Q,C,E,D):
    # D is normalized by tr D^2=2. The new diagonal is D / sqrt(2).
    z=D/np.sqrt(2)
    tr0=0;f0=0;v0=0
    pp=[P,Q];cc=[C/2,E/2];aa=[];bb=[];nn=[]
    for i,p in enumerate(pp):
        n=len(p);eye=np.eye(n)
        X=z@p@z
        r0=norm(root(z)@(eye-2*p)@root(z))**2
        tr0+=r0
        f0+=fid(X,cc[i])+fid(z@z-X,cc[i]+2*cc[1-i])-2*np.trace(cc[i]).real
        u0,u1=powers(p)
        # Choose the correct polar alignment of the two orthogonal outputs.
        L,d,R=np.linalg.svd(root(cc[i])@z@u0,full_matrices=False)
        minus=L@R@u0
        L,d,R=np.linalg.svd(np.vstack([root(cc[1-i])*np.sqrt(2),root(cc[i])])@z@u1,full_matrices=False)
        TT,pl=np.split(L@R@u1,2)
        P0=(pl+minus)/np.sqrt(2);N0=(pl-minus)/np.sqrt(2)
        aa.append(TT);bb.append(P0);nn.append(N0)
        assert norm(TT.conj().T@TT+P0.conj().T@P0+N0.conj().T@N0-eye)<2.e-8
        assert norm((P0-N0).conj().T@(P0-N0)/2-p)<2.e-8
    v0=sum(norm((aa[i]+bb[1-i])@z)**2 for i in [0,1])/4
    assert f0<=v0+3.e-7 and tr0+4*G*v0<S+1.e-8
    return tr0,f0,v0
def test(U,x,pair):
    k=len(x);X=np.diag(x);D=kron(X)
    fg,r,v=joint(U,X,der=False)
    P=sing(U);H=D@P@D;T=D@D
    m=len(U)//2
    Z=(U[:m,:k]+U[m:,k:])@X/2
    z0,z1=np.split(Z,2)
    C=np.hstack([z1,-z0]);C=C.conj().T@C/2
    E=tv(C);Q=tv(P)
    h=norm(root(D)@(P-J(P))@root(D))**2/2
    rs=norm(root(D)@(np.eye(2*k)-2*P)@root(D))**2
    err=abs(rs-r-4*h)
    z=fid(H,C)-2*np.trace(C).real
    real=z+fid(T-H,phi(C));model=z+fid(T-H,C+2*E)
    base=rs+4*G*model;delt=real-model
    if pair:
        r1,f1,v1=pair_test(P,Q,C,E,D)
        err=max(err,abs(r1-rs),abs(model-f1))
    err=max(err,v-real,base-S,fg-S+4*h-4*G*delt)
    assert err<3.e-7
    return err,delt,h,fg
if __name__=='__main__':
    rng=np.random.default_rng(924663)
    out=[];controls=[]
    for k in range(1,7):
        for j in range(14):
            p=max(2,(k+1)//2+j%4)
            A=qr(rand(rng,(4*p,2*k),j%2));x=rng.uniform(.03,1,k)
            out.append(test(A,x/norm(x),j<6))
            # exact sufficient condition JC=C, distinct nontrivial singlet blocks by column
            A0=qr(rand(rng,(4*p,2),j%2));B=np.kron(A0,np.eye(k))
            controls.append(test(B,x/norm(x),j<2))
    print('PASS transfer-pair projection',len(out)+len(controls),'cases with 48 explicit auxiliary pairs')
    print('max error',max(z[0] for z in out+controls),'max |delta| for product lift',max(abs(z[1]) for z in controls))
    print('positive deltas',sum(t[1]>1.e-7 for t in out),'unresolved sign',sum(G*t[1]>t[2]+1.e-7 for t in out))

