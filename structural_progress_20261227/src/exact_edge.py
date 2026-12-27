"""Endpoint obstruction. The rank drop follows from the determinant theorem,
not from a small numerical eigenvalue. All enclosures use Python integers.
Execute exact_curvature.py first to validate the algebraic critical root."""
import numpy as np
from math import isqrt
from fractions import Fraction as Q
from pathlib import Path
from exact_pair import U as u280, l as l280, r as r280
from pair_polynomial import _load_json_strict
from exact_curvature import sgn_bound,sign_at,derivative
from itertools import combinations
import time,sys
if not __debug__:raise RuntimeError('run without -O')
D=10**85
def ceil(a,b):return -((-a)//b)
def amp(A):return int(np.max(np.abs(A)))
def iv(a,b):
    assert a<=b
    h=(a+b)//2
    return Ball(h,b-h)
class Ball:
    """Every entry is (m +/- e)/D. All matrices are real."""
    def __init__(self,m,e=0):
        self.m=np.asarray(m,dtype=object)
        self.e=int(e)
        assert self.e>=0
    def __neg__(self):return Ball(-self.m,self.e)
    def __add__(self,R):
        if isinstance(R,int):
            return Ball(self.m+R*D,self.e)
        return Ball(self.m+R.m,self.e+R.e)
    __radd__=__add__
    def __sub__(self,R):return self+(-R)
    def __rsub__(self,R):return -self+R
    def __mul__(self,R):
        if isinstance(R,int):return Ball(self.m*R,self.e*abs(R))
        t=self.e*amp(R.m)+R.e*amp(self.m)+self.e*R.e
        return Ball((self.m*R.m)//D,ceil(t,D)+1)
    __rmul__=__mul__
    def __truediv__(self,j):
        assert type(j)==int and j>=1
        return Ball(self.m//j,ceil(self.e,j)+1)
    def __matmul__(self,R):
        t=(self.e*amp(R.m)+R.e*amp(self.m)+self.e*R.e)*self.m.shape[-1]
        return Ball((self.m@R.m)//D,ceil(t,D)+1)
    def tot(self):return Ball(int(self.m.sum()),self.m.size*self.e)
    def __getitem__(self,index):return Ball(self.m[index],self.e)
    @property
    def T(self):return Ball(self.m.T,self.e)
    def ends(self):
        assert self.m.size==1
        a=int(self.m.item())
        return (a-self.e,a+self.e)
    def norm(self):
        assert self.m.ndim==2
        return int(max(abs(self.m).sum(1)))+self.e*self.m.shape[1]
    def check(self,l,h,name,places=25):
        a,b=self.ends()
        assert a*Q(l).denominator>Q(l).numerator*D and b*Q(h).denominator<Q(h).numerator*D,(a,b,name)
        print(name,'x 10^'+str(places),'in',a*10**places//D,ceil(b*10**places,D),flush=True)
def bracket(a,b):
    return iv(a.numerator*D//a.denominator,ceil(b.numerator*D,b.denominator))
s=iv(l280*D//u280,ceil(r280*D,u280))
k=17+2*s-s*s
g4=s*s-s-18
l2=isqrt(2*D*D)
assert l2*l2<2*D*D<(l2+1)**2
sqrt2=iv(l2,l2+1)
idx0=[0,3,5,4,7,2]
perm=[8*b+4*a+d for a in (0,1) for b in (0,1) for d in range(4)]
def base():
    T=np.array([[1,-1],[1,1]],dtype=object)
    I=lambda n:np.eye(n,dtype=object)
    B=I(8)[:,idx0]
    J=np.kron(np.kron(T,T),I(2))@B@np.kron(T.T,I(3))
    a=[4*i+j for i in range(4) for j in range(2)]
    b=[0,1,2,6,7,8]
    A=np.zeros((16,12),object)
    A[np.ix_(a,b)]=B*D
    A[np.ix_([i+2 for i in a],[i+3 for i in b])]=J*l2//4
    X=np.diag([D,D,k.m.item()]*2)
    M=Ball(A,amp(J)+1)
    assert amp((M.T@M).m-I(12)*D)<=(M.T@M).e
    return M,Ball(X,k.e)
def basis(cross):
    vec=[]
    for n in (16,6):
        def p(j):return (j//2)%2 if n==16 else j//3
        for i in range(n):
            for j in range(i+int(n==16),n):
                if (p(i)!=p(j))!=cross:continue
                A=np.zeros((16,16),object);Y=np.zeros((6,6),object)
                if n==16:A[i,j]=D;A[j,i]=-D
                else:Y[i,j]=Y[j,i]=l2 if cross else D
                vec.append((Ball(A),Ball(Y,int(cross and n==6))))
    assert len(vec)==(73 if cross else 68)
    return vec
U,X=base()
def prod(A,B,d):
    return [sum(A[j]@B[i-j] for j in range(i+1) if j<len(A) and i-j<len(B)) for i in range(d+1)]
def inner(A,B,d):return sum((A[j]*B[d-j]).tot() for j in range(d+1) if j<len(A) and d-j<len(B))
def jt(M):return Ball(M.m.reshape(2,6,2,6).swapaxes(1,3).reshape(12,12),M.e)
def jet(V,Y,W=None,Z=None,d=2):
    A=[U];T=[X,Y]
    for j in range(1,d+1):A.append((V@A[-1])/j)
    if d==4:
        A=[A[0],A[1],A[2]+W@A[0],A[3]+W@A[1],A[4]+W@A[2]+(W@(W@A[0]))/2]
        T.append(Z)
    K=[(v[:8,:6]+v[8:,6:])/2 for v in A]
    B=prod(K,T,d);C=prod(B,[v.T for v in K],d)
    R=prod([v.T for v in A],[v[perm,:] for v in A],d)
    N=prod(R,[Ball(np.kron(np.eye(2,dtype=object),a.m),a.e) for a in T],d)
    v=inner(B,B,d)
    r=inner(N,[jt(a) for a in N],d)
    return s*inner(T,T,d)-r-g4*v,2*(v-inner(C,C,d))
def addvec(a,b):return tuple(u+v for u,v in zip(a,b))
def pencil(vec,c):
    t=time.monotonic()
    n=len(vec)
    def get(b):
        f,m=jet(*b)
        return f-c*m
    diag=[get(b) for b in vec]
    A=np.diag([int(v.m.item()) for v in diag]).astype(object)
    e=max(u.e for u in diag)
    for i,j in combinations(range(n),2):
        h=(get(addvec(vec[i],vec[j]))-diag[i]-diag[j])/2
        A[i,j]=A[j,i]=int(h.m.item());e=max(e,h.e)
        if j==n-1 and (i+1)%10==0:print('polarization rows',i+1,'seconds',int(time.monotonic()-t),flush=True)
    assert np.array_equal(A,A.T)
    return Ball(A,e)
def inverse_candidate(H):
    # Generate a rational preconditioner. No correctness assumptions.
    n=len(H.m)
    A=np.hstack([H.m.copy(),np.eye(n,dtype=object)*D])
    for i in range(n):
        d=A[i,i];assert d>D//10**8
        A[i]=A[i]*D//d
        x=A[:,i].copy();x[i]=0
        A-=x[:,None]*A[i,:][None,:]//D
    return Ball(A[:,n:])
def isolate(H):
    A=H[:-1,:-1];b=H[:-1,-1:]
    B=inverse_candidate(A)
    E=Ball(np.eye(len(A.m),dtype=object)*D)-B@A
    delta=E.norm()
    assert delta*10**40<D
    y=Ball(((-B)@b).m)
    d=ceil((B@(A@y+b)).norm()*D,D-delta)
    assert d*10**40<D
    print('I-BA norm ceiling x 10^52',ceil(delta*10**52,D),'solution err ceiling x 10^52',ceil(d*10**52,D),flush=True)
    z=Ball(np.vstack([y.m,[[D]]]),d)
    v=H@z
    assert amp(v.m)<=v.e # sanity, not the reason for the rank drop
    return z
def combine(vec,z):
    return tuple(sum(z[i,0]*v[j] for i,v in enumerate(vec)) for j in range(2))
def root():
    J=_load_json_strict(Path('checks/curvature_root.json'))
    L,H=map(Q,J['interval'])
    assert Q('0.04958184413')<L<H<Q('0.04958184414') and H-L<Q(1,10**52)
    P=[tuple(v) for v in J['root_polynomial']]
    assert sign_at(P,L)>0>sign_at(P,H) and sgn_bound(derivative(P),L,H)<0
    return bracket(L,H)
def main():
    c=root()
    q=_load_json_strict(Path('checks/edge_directions.json'));I=q['idx']
    assert len(I)==len(set(I))==56 and all(type(i)==int and 0<=i<73 for i in I)
    assert len(q['corr'])==68 and q['den']==10**6 and all(type(i)==int for i in q['corr'])
    T=basis(True);J=[T[i] for i in I]
    H=pencil(J,c)
    z=isolate(H)
    V,Y=combine(J,z)
    W,Z=combine(basis(False),Ball(np.array(q['corr'],dtype=object)[:,None]*(D//q['den'])))
    f,m=jet(V,Y)
    m.check('1.46','1.47','M2')
    e=(f-c*m).ends();assert e[0]<=0<=e[1] and (e[1]-e[0])*10**32<D
    print('H2 contains zero; rank deficiency from the paired determinant quotient',flush=True)
    F,M=jet(V,Y,W,Z,d=4)
    (F-c*M).check('-.803','-.802','H4')
    F0,M0=jet(V,Y,0*W,0*Z,d=4)
    (F0-c*M0).check('10.23','10.24','H4 without correction')
    print('PASS endpoint obstruction by integer intervals, scale',D,flush=True)
if __name__=='__main__':main()

