if not __debug__: raise RuntimeError('run without -O')
"""Physical Bell endpoints for the unsigned symmetric gate.
Use only ordinary matrix products, Gram realignment, and the spin relaxation.
"""
from spin_relax import *
from full_space import Full,swap_rows
from adversary import rand,qr,cubic
import sys
from itertools import product
def costs():
    # Coefficients of 2F_{0p} and 2F_{0q} on products C_a x C_c^T.
    U=np.zeros((4,64),int)
    for i,j,h in product(range(2),range(2),range(4)):
        a=(1-i)*4+2*i+j;c=(1-j)*4+h
        U[h,8*a+c]+=(-1)**(i+j)
    P=U[[0,2,1,3]];Q=U.copy()
    D=P-Q;E=(P+Q)@(np.eye(64)-F)
    def cost(X):
        B=shape(X.T@X)/4
        return (B+B.T)/2
    return cost(D),cost(E),P,Q
D,E,C0,C1=costs()
def test():
    rng=np.random.default_rng(8172026)
    worst=0.;count=0
    for m,ic,j in product([4,6,8,10,12,16],[0,1],range(6)):
        A=qr(rand(rng,(2*m,2*m),ic))
        x=np.exp(rng.uniform(-10,2,m)) if j%2 else np.ones(m)
        x=x/np.linalg.norm(x)
        if j==5 and m%4==0:
            A,X=cubic(m,m//4);x=X.diagonal()
        H,Q=sample(A,x)
        B=swap_rows(2*m)@A;u=Full((A,B,B,A))
        V=u.metrics(np.diag(x),np.diag(x))[0]
        d=G*np.vdot(D,Q).real;e=G*np.vdot(E,Q).real/(2*(S+1))
        r=phys(H,Q)[1]
        t=phys(H,Q)[2]
        # Independent matrix contraction with physical endpoint maps.
        L=A.reshape(4,m//2,2,m).transpose(2,0,1,3)[::-1].copy();L[1]*=-1
        L=L.reshape(8,m//2,m)
        Y=np.einsum('aij,bcj,j->abic',L,L,x).reshape(64,-1)
        hp=u.lift(2,np.diag(x));hq=u.lift(3,np.diag(x))
        U0=C0@Y/2;U1=C1@Y/2
        T0=U1.reshape(4,m//2,m//2).swapaxes(1,2).reshape(4,-1)
        T1=U0.reshape(4,m//2,m//2).swapaxes(1,2).reshape(4,-1)
        diff=max(abs(d-V['Dpq']),abs(e-V['Dab']),abs(r-V['r']),abs(t-V['v']))
        for h,M,N in [(hp,U0,T0),(hq,U1,T1)]:
            for l,L0 in enumerate((M,N)):
                diff=max(diff,np.linalg.norm(2*u.restrict(l,h).ravel()-L0.ravel()))
        worst=max(worst,diff);count+=1
    assert worst<1e-11,worst
    print('PASS independent Bell endpoint vectors and two deficits',count,'gates worst',worst,flush=True)
def run(kind):
    import leak_dual as le
    import phase_dual as ph
    from phase_focus import focus
    def sign(a,b):return le.f_r-G*a*D-G/(2*(S+1))*b*E
    ref=le.f_r.copy()
    if kind=='free':
        prog=le.probdata('free',1.)
        for a,b in [(0,1),(1,0),(1,1)]:
            le.f_r=sign(a,b)
            prog('bellfree_'+str(a)+str(b))
            le.f_r=ref
    else:
        ph.f_r=sign(1,1)
        for name,fr,it in [('bell1',[1.],1),('bell2',[.8,1.7],1)]:
            focus(name,fr,it)
if __name__=='__main__':
    test()
    for arg in sys.argv[1:]:run(arg)

