"""Numerical independent second-variation tests and transverse ratios."""
from pair_hess import *
from pair_polynomial import matrices
from scipy.linalg import expm
P,L=matrices(1,True)
def form(D,r,z):
    X=(D@np.array([1,S,S*S]))
    return sum(X[i,j]*r**i*z**j for i in range(3) for j in range(3))/(4*(1+z*z))
def sample():
    rng=np.random.default_rng(2334556);worst=np.zeros(3)
    for j in range(32):
        z=rng.uniform(-1,1);r=rng.uniform(-1,1)
        T=rotation(np.arctan(z))
        Z=rng.standard_normal((8,8))
        A,W,X=make(T,abs(r),Z,int(np.sign(r)))
        Y=normalized(X)
        def q(t):
            f,_,_,m0,_=independent(expm(t*W)@A,Y)
            return norm(X)**2*np.array([S-f,m0])
        h=4.e-4;v=Z.ravel()
        d=(16*q(h)-q(2*h)-15*q(0))/(12*h*h)
        H=form(P,r,z);M=form(L,r,z)
        e=np.abs(d-[v@H@v,v@M@v])/np.maximum(1.,abs(d))
        F1,F2,C=forms(T)
        worst=np.maximum(worst,[*e,norm(H-F1-r*r*F2+2*r*C)])
    print('FD 32 worst Q,m0,other formula',worst,flush=True)
    assert worst.max()<3.e-8
def scan():
    for z in (0,.001,.1,.3,.6,.9,1.):
        rows=[]
        for r in [-1.,-.99,-.9,-.6,-k,-.1,-.01,0.,.01,.05,.15,.3,k,.5,.7,.9,.99,1.]:
            Q=form(P,r,z);M=form(L,r,z)
            d,u=np.linalg.eigh(Q);sel=d>1.e-10
            U=u[:,sel]/np.sqrt(d[sel])
            ma=np.linalg.eigvalsh(U.T@M@U).max()
            leak=norm(M@u[:,~sel])
            rows.append(1/ma)
            assert leak<1e-6,(z,r,leak)
        print('z',z,'min',min(rows),'ratios',np.round(rows,5),flush=True)
if __name__=='__main__':sample();scan()

