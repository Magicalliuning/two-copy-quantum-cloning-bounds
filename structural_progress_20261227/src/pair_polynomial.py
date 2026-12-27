"""Exact cubic-field determinant for the Hessian of any two cubic blocks.
The only native routine evaluates/interpolates a 28-by-28 modular determinant.
All coefficient sizes are checked before residue conversion. The full lifting
modulus is larger than twice the a priori height bound for each coefficient.
"""
import numpy as np
import json,sys,time,ctypes as ct
from itertools import product
from pathlib import Path
from math import prod,isqrt
from exact_cubic import one,k,g4,zero,s,mul,add,sub,times,total,swap
from fractions import Fraction as F
if not __debug__: raise RuntimeError('run without -O')
def interpol(Y):
    a,b,c=Y
    assert not np.any((b-c)%2)
    return np.stack([a,(b-c)//2,(b+c)//2-a])
def data(a,z,loss=False):
    # Four times (1+z^2) times Q, before substituting k for a.
    T=np.array([[1,-z],[z,1]],dtype=np.int64)
    Z=np.eye(64,dtype=np.int64).reshape(64,8,8)
    sw=[swap(i) for i in range(8)]
    V=np.array([[0,3,5],[4,7,2]])
    lam=np.zeros(8,dtype=np.int64);lam[V]=[[1,a,a],[a,1,a]]
    high=np.zeros_like(lam);high[V[:,:2]]=1
    x=np.array([1,1,a])
    def M(Z,U):
        W=Z-Z[:,sw][:,:,sw]
        R=4*(1+z*z)*np.einsum('aij,bij,i->ab',W,W,lam)
        K=np.einsum('aigjd,ij->agd',Z[:,V].reshape(64,2,3,2,4),U)
        d=2*(1+z*z)*np.einsum('aij,bij,i->ab',Z,Z,high)
        if loss:
            K0=K[:,:,[0,3,0]].copy();K0[:,:,2]=0
            return 2*(d+np.einsum('agd,bgd,g->ab',K,K,x*x*[-1,-1,1])),K0
        E=d-np.einsum('agd,bgd,g->ab',K,K,x*x)
        return R,E
    if loss:
        A,K=M(Z,T);B,L=M(Z.transpose(0,2,1),T.T)
        Q=L.swapaxes(1,2)-K
        C=-4*np.einsum('agh,bgh,g,h->ab',Q,Q,x,x,optimize=True)
        H=np.stack([A,C,B]);assert abs(H).max()<=512
        return H
    D=(Z[:,sw]-Z[:,:,sw])[:,V][:,:,:,V]
    N=np.einsum('aigjh,tj->aigth',D,T)
    R=-8*np.einsum('aigth,btgih,g,h->ab',N,N,x,x,optimize=True)
    H=np.array([M(Z,T),(R,np.zeros_like(R)),M(Z.transpose(0,2,1),T.T)])
    assert abs(H).max()<=512
    return H
def matrices(loss_factor=F(0),full=False):
    arg=(0,1,-1)
    B=interpol([interpol([data(a,z) for z in arg]) for a in arg])
    # k, z, t, type, i, j
    P=np.array([[mul(v,w) for w in (one,g4)] for v in (one,k,mul(k,k))],dtype=np.int64)
    assert abs(P).max()<2**15 and abs(B).max()<2**14
    Q=np.einsum('azthij,ahc->tzijc',B,P)
    if loss_factor:
        E=interpol([interpol([data(a,z,True) for z in arg]) for a in arg])
        M=np.einsum('aztij,ac->tzijc',E,P[:,0])
        if full:return Q,M
        assert max(abs(loss_factor.numerator),abs(loss_factor.denominator))<=10000
        Q=loss_factor.denominator*Q-loss_factor.numerator*M
    assert np.array_equal(Q,Q.swapaxes(2,3))
    eps=np.array([(-1)**v.bit_count() for v in range(64)])
    assert np.array_equal(Q,Q[:,:,::-1,::-1,:]*eps[None,None,:,None,None]*eps[None,None,None,:,None])
    # Four unused/unused coordinates and four private output directions.
    unused=set(8*i+j for i in (1,6) for j in (1,6))
    assert not np.any(Q[:,:,list(unused)])
    anchors={8*3+2,8*3+3,8*4+4,8*4+5}
    # Columns of (T x T x elementary private map) are null for every z.
    def W(z):
        T=np.array([[1,-z],[z,1]])
        return np.array([np.kron(np.kron(T,T),u).ravel() for u in np.eye(4,dtype=np.int64).reshape(4,2,2)]).T
    V=interpol([W(z) for z in arg])
    assert np.array_equal(V[0,list(sorted(anchors))],np.eye(4,dtype=int)[[2,3,0,1]])
    assert not np.any(V[1:,list(anchors)])
    assert abs(Q).max()<10**6 and abs(V).max()<=2
    for d in range(5):
        assert not np.any(sum(np.einsum('tijc,jk->tikc',Q[:,d-b],V[b]) for b in range(3) if 0<=d-b<=2))
    keep=[i for i in range(32) if i not in (unused|anchors)]
    assert len(keep)==28
    C=np.eye(64,dtype=np.int64)[keep]
    def restrict(c):
        u=C+c*C[:,::-1]*eps
        R=np.einsum('mi,tzijc,nj->tzmnc',u,Q,u//1,optimize=True)
        assert np.array_equal(R,R.swapaxes(2,3))
        return R
    return [restrict(1),restrict(-1)]
def split_primes():
    # Distinct roots of s^3-2s^2-17s+2. Only the verified factorizations are used.
    import sympy as sy
    t=sy.Symbol('t');h=999999999
    while True:
        p=int(sy.prevprime(h));h=p
        root=sorted(map(int,sy.polys.polytools.ground_roots(t**3-2*t**2-17*t+2,t,modulus=p)))
        if len(root)!=3:continue
        roots=[x%p for x in root]
        assert len(set(roots))==3
        assert all((x**3-2*x*x-17*x+2)%p==0 for x in roots)
        assert 10**8<p<10**9 and all(p%q for q in range(2,isqrt(p)+1))
        yield p,roots
def modular(A,p,r):
    b=np.array([1,r,r*r%p],dtype=np.int64)
    assert abs(A).max()<10**6 and p<10**9
    M=np.ascontiguousarray((A@b)%p,dtype=np.uint32)
    assert M.shape==(3,3,28,28)
    y=np.zeros((57,57),np.uint32)
    native(M.ctypes.data,p,y.ctypes.data)
    assert np.all(y<p)
    return y.astype(np.int64)
def unroot(ys,p,roots):
    ret=np.zeros((57,57,3),np.int64)
    for i,r in enumerate(roots):
        t,u=[q for q in roots if q!=r];b=pow((r-t)*(r-u),-1,p)
        coeff=np.array([(t*u*b)%p,(-b*(t+u))%p,b])
        ret=(ret+ys[i][:,:,None]*coeff)%p
    return ret
def polymod(H,p):
    # Independent list-based Gaussian elimination at fresh points.
    A=[[int(q)%p for q in row] for row in H];v=1;n=len(A)
    for i in range(n):
        j=next((j for j in range(i,n) if A[j][i]),None)
        if j is None:return 0
        if j!=i:A[j],A[i]=A[i],A[j];v=-v
        v=v*A[i][i]%p;d=pow(A[i][i],-1,p)
        for j in range(i+1,n):
            if A[j][i]:
                e=A[j][i]*d%p
                A[j]=[(u-e*w)%p for u,w in zip(A[j],A[i])]
    return v
def spot(H,B,p,r,t,z):
    v=[1,r,r*r%p];A=np.array(H@np.array(v),object)
    L=sum(A[i,j]*pow(t,i,p)*pow(z,j,p) for i,j in product(range(3),repeat=2))
    a=polymod(L,p)
    y=B@np.array(v,dtype=object)
    b=sum(int(y[i,j])*pow(t,i,p)*pow(z,j,p) for i,j in product(range(57),repeat=2))%p
    assert a==b,(p,r,t,z,a,b)
def heights(M):
    # ||a+bs+cs²||=|a|+8|b|+64|c| is submultiplicative.
    assert 2+17*8+2*64<8**3
    sizes=(abs(M)@np.array([1,8,64])).sum(axis=(0,1,3))
    assert len(sizes)==28
    return prod(map(int,sizes))
def determinants(loss=F(0)):
    global native
    native=ct.CDLL('./bin/pair_det.so').surface
    native.argtypes=[ct.c_void_p,ct.c_uint32,ct.c_void_p];native.restype=None
    ms=matrices(loss);limit=max(map(heights,ms))
    out=np.zeros((2,57,57,3),object)
    q=1;ps=[];st=time.monotonic()
    print('orders=28,28; height bits',limit.bit_length(),flush=True)
    for p,roots in split_primes():
        mods=[]
        for M in ms:
            ys=[modular(M,p,t) for t in roots]
            z=unroot(ys,p,roots)
            for j,t in enumerate(roots):spot(M,z,p,t,60+77*j,109*j+157)
            mods.append(z)
        m=np.array(mods,dtype=object)
        out=out+((m-out)*pow(q,-1,p)%p)*q
        q*=p;ps.append([p,roots])
        print('verified modulus',p,'bits',q.bit_length(),'seconds',round(time.monotonic()-st,1),flush=True)
        if q>2*limit:break
    out=np.where(out>q//2,out-q,out)
    assert np.all(np.abs(out)<=limit)
    for j,A in enumerate(out):
        nz=np.array(np.nonzero(np.any(A!=0,axis=2)))
        print('sector',j,'support',nz.shape[1],nz.min(axis=1),nz.max(axis=1),'height bits',max(map(lambda x:abs(int(x)).bit_length(),A.ravel())),flush=True)
        assert not np.any(A[:,1::2])
    ret=dict(det=out.tolist(),primes=ps,height=limit)
    if loss:ret.update(loss=str(loss))
    return ret
def _load_json_strict(path):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    def _no_bool(x):
        if isinstance(x, bool): raise ValueError('unexpected JSON bool')
        if isinstance(x, dict):
            for v in x.values(): _no_bool(v)
        elif isinstance(x, list):
            for v in x: _no_bool(v)
    out=json.loads(Path(path).read_text(encoding='utf-8'),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
    _no_bool(out)
    return out
def _check_det_ints(det):
    def _walk(x):
        if isinstance(x, list):
            for y in x: _walk(y)
        elif type(x) is not int:
            raise ValueError(f'non-int det entry: {x!r}')
    _walk(det)
if __name__=='__main__':
    q=F(sys.argv[1]) if len(sys.argv)>1 else F(0)
    d=determinants(q);f=Path('checks/pair_det'+('_'+str(q).replace('/','_') if q else '')+'.json')
    if f.exists():
        stored=_load_json_strict(f)
        _check_det_ints(stored['det'])
        assert d==stored
    else:f.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print('PASS exact interpolation and signed integer recovery')

