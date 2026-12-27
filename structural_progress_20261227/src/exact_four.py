"""Integer upper checks for four independently rounded unitaries.
Reads all decimal entries as exact rationals. Uses a separate general
mixed block; symmetry is not assumed. See POLAR_CHECKS.md.
"""
from exact_near import *
from glob import glob
if not __debug__: raise RuntimeError('run without -O')
def rational_polar(z,n):
    nums=[[Q(a[j]) for a in z] for j in [0,1]]
    d=lcm(*(v.denominator for a in nums for v in a))
    A=tuple(np.array([int(a*d) for a in b],object).reshape(n,n) for b in nums)
    I=identity(n)
    K=add(mul(ah(A),A),constant(-d**2,I))
    mx=max((abs(K[0])+abs(K[1])).sum(axis=1))
    assert (1<<40)*mx<d*d and n<=48
    M=mul(K,K)
    P=add(add(constant(16*d**6,I),constant(-8*d**4,K)),add(constant(6*d*d,M),constant(-5,mul(K,M))))
    B=tuple(a*unit//(16*d**7) for a in mul(A,P))
    D=add(mul(ah(B),B),constant(-unit**2,I))
    assert max((abs(D[0])+abs(D[1])).sum(axis=1))<1<<(2*bits-150)
    return B
def independent_gates(path):
    with open(path) as fd:
        a,b=map(int,fd.readline().split()[:2]);out=[]
        for n in (4*a,4*a,4*b,4*b):
            out.append(rational_polar([fd.readline().split() for _ in range(n*n)],n))
    return out
def E(A,flip=False):
    m=len(A[0])//2
    if flip:A=tuple(a.reshape(2,2,m//2,2*m).swapaxes(0,1).reshape(2*m,2*m) for a in A)
    K=tuple(a[:m,:m]+a[m:,m:] for a in A)
    return mul(ah(K),K)
def mixed(U):
    A,B,C,D=U
    m,n=len(A[0])//2,len(C[0])//2
    def cross(A,B):
        h=len(A[0])//2
        return [x.reshape(2,h,2,h).transpose(0,2,1,3) for x in mul(ah(A),B)]
    def local(X,Y):
        return constant(g*unit//2,tuple(np.kron(x,np.eye(n,dtype=object))+np.kron(np.eye(m,dtype=object),y) for x,y in zip(X,Y)))
    R=cross(A,B);S0=cross(C,D)
    Va=local(E(A),E(C,True));Vb=local(E(B,True),E(D))
    T=[]
    for i,j in product(range(2),repeat=2):
        a,b=R[0][i,j],R[1][i,j];c,d=S0[0][j,i],S0[1][j,i]
        T.append((np.kron(a,c)-np.kron(b,d),np.kron(a,d)+np.kron(b,c)))
    Z=reduce(add,T);ZT=ah(Z)
    G,H=[np.block([[p,q],[r,w]]) for p,q,r,w in zip(Va,Z,ZT,Vb)]
    assert np.array_equal(G,G.T) and np.array_equal(H,-H.T)
    return G,H
def testfour(path,rep=True):
    t=time.monotonic()
    U=independent_gates(path)
    G,H=mixed(U);n=len(G)
    P=(-G)//(unit**3)
    for i in range(n):
        P[i,i]+=left-(1<<(bits-144))-2*n
    Q0=np.triu((-H)//unit**3,1);L=Q0-Q0.T
    v=native(P,L)
    if rep:assert reference(P,L)==v
    return dict(file=path,order=n,min_pivot_log2=v,independent=rep,strict=True,sec=round(time.monotonic()-t,3))
def audit(path):
    from full_space import read as get,Full
    U=independent_gates(path)
    G,H=mixed(U);n=len(G)
    L=(np.array(G,float)+1j*np.array(H,float))/float(unit**4)
    D=tuple((np.array(a,float)+1j*np.array(b,float))/float(unit) for a,b in U)
    Z=Full(D)
    rng=np.random.default_rng(54271)
    err=0
    for _ in range(4):
        q=rng.normal(size=n)+1j*rng.normal(size=n)
        xp,xq=np.split(q,2)
        a,y=Z.metrics(xp,xq)
        err=max(err,abs(a['f']-np.vdot(q,L@q).real/np.vdot(q,q).real))
    assert err<1e-10
    return err
if __name__=='__main__':
    files=sorted(glob('data/*_gen_*.txt')+glob('checks/random_gen_*.txt'))
    assert len(files)==23
    if len(sys.argv)>1 and sys.argv[1]=='audit':
        print('PASS physical audit 23 gates x 4 independent vectors, max error',max(audit(p) for p in files),flush=True)
    else:
        for p in files:print(json.dumps(testfour(p)),flush=True)
        print('PASS strict polar upper bounds for 23 general gates',file=sys.stderr,flush=True)

