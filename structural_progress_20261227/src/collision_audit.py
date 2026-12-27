"""Independent physical gate derivatives and finite-amplitude cross-checks
at repeated copies with up to five coincident axes. No field routines."""
import numpy as np
from scipy.linalg import expm
from adversary import joint,norm,dot,S
k=2/S
kron=np.kron
I=np.eye(2)
D=np.diag([1.,-1.]);E=np.array([[0.,1.],[1.,0.]])
J=D@E
V=np.eye(8)[:,[0,3,5,4,7,2]]
X0=np.diag([1,1,k])
coef=[(41346+9898*S-2968*S*S)/4393,(403210+43968*S-22122*S*S)/3497]
def gate(z,t):
    # Return the physical isometry and unnormalized symmetric state.
    L,A,B=z;h=len(L)
    O=np.zeros((8*h,8*h),complex);G=np.zeros((6*h,6*h),complex)
    for H,m in [(-J,A),(1j*E,B)]:
        O+=kron(kron(kron(H,I)+kron(I,H),I),m)
        G+=kron(kron(H,np.eye(3)),m)
    return expm(t*O)@kron(V,np.eye(h))@expm(-t*G),kron(X0,np.eye(h)+t*L)
def value(U,X):
    f,_,_,g=joint(U,X/norm(X));n=len(U)
    W=g[:n*n].reshape(n,n);Y=g[n*n:].reshape(X.shape)
    return (S-f)*norm(X)**2,-norm(X)**2*W,2*(S-f)*X-norm(X)*Y
def basis(im):
    for n in [8,3]:
        for i in range(n):
            for j in range(i+int(im or n==3),n):
                X=np.zeros((n,n),complex);a=1j if im else 1.
                X[i,j]=a
                if i!=j:X[j,i]=-a if im or n==3 else a
                if n==8:yield X,np.zeros((3,3))
                else:yield np.zeros((8,8)),X
def derivpair(i,j):
    im=j==2
    axes=list(basis(im));U=kron(V,I).astype(complex);X=kron(X0,I).astype(complex)
    P=[(kron(a,J),kron(b,J)) for a,b in axes]
    def grad(A,T):
        _,W,Y=value(A,T)
        return np.array([dot(W,a)+dot(Y,b) for a,b in P])
    def deriv(q):
        return np.column_stack([(grad(expm(q*a)@U,X+q*b)-grad(expm(-q*a)@U,X-q*b))/(2*q) for a,b in P])
    M=(4*deriv(1e-4)-deriv(2e-4))/3
    assert norm(M-M.T)<1e-8
    Z=[np.zeros_like(I) for _ in range(3)];Z[i]=D;Z[j]=E
    def first(q):return (grad(*gate(Z,q))+grad(*gate(Z,-q))-2*grad(U,X))/(2*q*q)
    q=.0008
    g=(4*first(q)-first(2*q))/3
    d,_,rank,_=np.linalg.lstsq(M,-g,rcond=1e-8)
    assert rank==(26 if im else 28) and norm(M@d+g)<2e-6
    print('numerical normal',i,j,'rank',rank,'residual',norm(M@d+g),flush=True)
    return [sum(v*t[b] for v,t in zip(d,axes))/2 for b in [0,1]]
def check():
    rng=np.random.default_rng(27334515)
    pairs=[(0,1),(0,2),(1,2)]
    correction=[derivpair(i,j) for i,j in pairs]
    errors=[];stat=[]
    for h in [2,3,4,5]:
        for _ in range(6):
            Z=[]
            for j in range(3):
                B=rng.normal(size=(h,h));B+=B.T;Z.append(B/norm(B))
            C=[Z[i]@Z[j]-Z[j]@Z[i] for i,j in pairs]
            w,y=[sum(kron(p[j],c) for p,c in zip(correction,C)) for j in [0,1]]
            predicted=sum(coef[int(i==2)]*norm(c)**2 for i,c in enumerate(C))
            def e(t):
                U,X=gate(Z,t)
                B=expm(t*t*w)@U;Y=X+t*t*y
                f,g,r=value(B,Y)
                return f, norm(g)+norm(r)
            def sym(t):
                a,g=e(t);b,h0=e(-t)
                return (a+b)/(2*t**4),abs(g+h0)
            t=.012
            a,g=sym(t);b,h0=sym(t/2);c,d=sym(t/4)
            ext=(4*b-a)/3
            errors.append(abs(ext-predicted)/(1+predicted))
            stat.append(g/h0)
        print('multiplicity',h,'max relative quartic difference',max(errors[-6:]),'min halving factor for full gradient',min(stat[-6:]),flush=True)
    assert max(errors)<.0001 and min(stat)>6
    print('PASS physical quartic audit',len(errors),'tests, largest scaled discrepancy',max(errors),flush=True)
if __name__=='__main__':check()

