"""Strict dimension-specific upper checks at the exact unitary polar factors of
the saved symmetric gates. Input decimal strings or binary64 components are
converted to rational numbers before any matrix calculation. No BLAS calls.
"""
import math,json,sys,ctypes as ct,time
import numpy as np
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from functools import reduce
from math import lcm
from random import Random
if not __debug__: raise RuntimeError('run without -O')
bits=176;unit=1<<bits
def f(x):return x**3-2*x*x*unit-17*x*unit**2+2*unit**3
left=5*unit;right=6*unit
while right-left>1:
    h=(left+right)//2
    if f(h)<0:left=h
    else:right=h
g=1+4*unit**2//(left-unit)
assert f(left)<0<f(right) and g*(left-unit)>4*unit**2 and 0<g<unit
def native(G,H):
    n=len(G);assert G.shape==H.shape==(n,n)
    assert np.array_equal(G,G.T) and np.array_equal(H,-H.T)
    arr=[str(x).encode() for i in range(n) for j in range(i,n) for x in (G[i,j],H[i,j])]
    assert len(arr)==n*(n+1)
    buf=(ct.c_char_p*len(arr))(*arr)
    values=(ct.c_int*n)()
    code=prove(n,buf,values)
    if code==0:return min(values)-1-bits
    if code<-n:raise RuntimeError('native failure '+str(code))
    raise ArithmeticError('nonpositive pivot '+str(-code))
prove=ct.CDLL('./bin/near_schur.so').prove
prove.argtypes=[ct.c_int,ct.POINTER(ct.c_char_p),ct.POINTER(ct.c_int)];prove.restype=ct.c_int
def reference(G,H):
    A=[[(int(a),int(b)) for a,b in zip(r,s)] for r,s in zip(G,H)]
    n=len(G);mb=10**6
    for i in range(n):
        den=A[i][i][0]
        if den<=0:raise ArithmeticError('nonpositive pivot '+str(i+1))
        mb=min(mb,den.bit_length()-1-bits)
        for j in range(i+1,n):
            a,b=A[i][j]
            for k in range(j,n):
                c,d=A[i][k];e,z=A[j][k]
                A[j][k]=(e-((a*c+b*d)//den)-2*(n-i)*(j==k),z-((a*d-b*c)//den))
    return mb
def check_native():
    rng=Random(2773356);ok=0
    for n in [1,2,4,9,16,31]:
        for trial in range(10):
            def build():
                return np.array([[rng.randint(-2**122,2**122) for _ in range(n)] for _ in range(n)],object)
            X,Y=build(),build()
            if trial%2==0:Y*=0
            G=X@X.T+Y@Y.T;H=Y@X.T-X@Y.T
            if trial%3==0:G[-1,-1]=-1
            try:a=reference(G,H)
            except ArithmeticError as e:a=str(e)
            try:b=native(G,H)
            except ArithmeticError as e:b=str(e)
            assert a==b,(trial,a,b)
            if trial%3==0:assert type(a)==str
            else:assert type(a)==int
            ok+=1
    print('PASS integer Hermitian Schur reference cases',ok,flush=True)
def mul(A,B):
    a,b=A;c,d=B
    return a@c-b@d,a@d+b@c
def ah(A):
    a,b=A;return a.T,-b.T
def ic(A):return A[0],-A[1]
def add(A,B):return A[0]+B[0],A[1]+B[1]
def constant(k,A):return A[0]*k,A[1]*k
def identity(n):
    return np.eye(n,dtype=object),np.zeros((n,n),object)
def read(f):
    p=Path(f)
    if p.suffix=='.npz':
        V=np.load(p,allow_pickle=False)['A']
        nums=[[Q(*v.as_integer_ratio()) for v in a.ravel()] for a in [V.real,V.imag]]
    else:
        with p.open() as stream:
            md,m0,ne,sg,*_=map(int,stream.readline().split()[:4])
            assert md==ne==sg==0
            nums=[[Q(x) for _ in range(2*m0) for x in stream.readline().split()],[Q(0)]*(2*m0)**2]
    D=lcm(*(x.denominator for a in nums for x in a));n=math.isqrt(len(nums[0]))
    assert n**2==len(nums[0])==len(nums[1]) and n%4==0 and n<=48
    return tuple(np.array([int(x*D) for x in a],dtype=object).reshape(n,n) for a in nums),D
def polar(p):
    A,d=read(p);n=len(A[0]);I=identity(n)
    assert all(type(v)==int for B in A for v in B.flat)
    K=add(mul(ah(A),A),constant(-d**2,I))
    h=max((abs(K[0])+abs(K[1])).sum(axis=1))
    assert (1<<40)*h<d*d,(p,h,d*d)
    L=mul(K,K);M=mul(K,L)
    H=add(add(constant(16*d**6,I),constant(-8*d**4,K)),add(constant(6*d*d,L),constant(-5,M)))
    C=tuple((A1*unit)//(16*d**7) for A1 in mul(A,H))
    # Error in operator norm <= 4*2^-160 + 2*48*2^-176 < 2^-156.
    assert 4*(1<<16)+96<(1<<20)
    E=add(mul(ah(C),C),constant(-unit**2,I))
    assert max((abs(E[0])+abs(E[1])).sum(axis=1))<1<<(2*bits-150)
    return C
def stages(A):
    n=len(A[0]);m=n//2
    K=tuple(t[:m,:m]+t[m:,m:] for t in A)
    E=mul(ah(K),K)
    R=mul(ah(A),tuple(t.reshape(2,2,n//4,n).swapaxes(0,1).reshape(n,n) for t in A))
    R=tuple(t.reshape(2,m,2,m).swapaxes(1,2) for t in R)
    assert np.array_equal(E[0],E[0].T) and np.array_equal(E[1],-E[1].T)
    assert np.array_equal(R[0],R[0].transpose(1,0,3,2))
    assert np.array_equal(R[1],-R[1].transpose(1,0,3,2))
    # Common denominator Q^4. E stored at 4Q², gamma at Q; V needs multiplier g*Q/2.
    E=constant(g*(unit//2),E)
    V=tuple(np.kron(x,np.eye(m,dtype=object))+np.kron(np.eye(m,dtype=object),x) for x in E)
    T=[]
    for a,b in product(range(2),repeat=2):
        u,v=R[0][a,b],R[1][a,b]
        w,y=R[0][b,a],R[1][b,a]
        P=np.kron(u,w)-np.kron(v,y)
        L=np.kron(u,y)+np.kron(v,w)
        T.append((P,L))
    T=reduce(add,T)
    for Z in [V,T]:
        assert np.array_equal(Z[0],Z[0].T) and np.array_equal(Z[1],-Z[1].T)
    return V,T
def limit(V,T,sign,sector,margin=144):
    m=math.isqrt(len(V[0]))
    i,j=np.triu_indices(m,int(sector==-1));n=len(i)
    key=i*m+j;fkey=j*m+i
    def part(A):return A[np.ix_(key,key)]+sector*A[np.ix_(key,fkey)]
    Z=[-(part(v)+sign*part(t)) for v,t in zip(V,T)]
    # The (ij + sigma ji)/sqrt(2) columns have norm 1 or sqrt(2).
    # Congruence multiplies the 72*2^-156 polar error by at most 2.
    assert 144*(1<<margin)<(1<<156)
    P=Z[0]//unit**3;Q0=Z[1]//unit**3
    for l in range(n):
        P[l,l]+=left*(1+int(i[l]==j[l]))-(1<<(bits-margin))-2*n
        assert not Q0[l,l]
    # Hermitianize by using upper triangle, with modulus error <2 per entry.
    H=np.triu(Q0,1);H=H-H.T
    return P,H
def test(p,independent=False):
    A=polar(p);m=len(A[0])//2
    V,T=stages(A);piv=[]
    for sector,sign in product([1,-1],repeat=2):
        B=limit(V,T,sign,sector)
        w=native(*B)
        if independent:assert reference(*B)==w
        piv.append(w)
    return dict(file=p,m=m,min_pivot_log2=piv,minbound=min(piv),certified='V+T,V-T < s I')
def selection():
    paths=[]
    for k in ('base_cont_','joint_','dense_','compress_','cayley_','path_'):
        files=Path('data').glob(k+('*txt' if k=='base_cont_' else '*.npz'))
        paths+=sorted(str(p) for p in files)
    paths+=sorted(str(p) for p in Path('checks').glob('family_*.npz'))
    paths+=['checks/ratio_float.npz']
    return paths
def main(args):
    if args[0]=='test':
        check_native()
        for f in ['data/base_cont_14_0_5511.txt','data/cayley_C04_281009.npz','data/cayley_C24_281049.npz','checks/family_1_12.npz']:
            t=time.monotonic();print(f,flush=True)
            print(test(f,'C04' in f),'sec',round(time.monotonic()-t,2),flush=True)
        return
    if args[0]=='group':
        group,mod=map(int,args[1:3]);allfiles=selection()
        files=allfiles[group::mod]
    else:files=args
    fail=0;st=time.monotonic()
    for p in files:
        t=time.monotonic()
        try:d=test(p)
        except (AssertionError,ArithmeticError) as e:d=dict(file=p,error=str(e));fail+=1
        print(json.dumps(dict(**d,sec=round(time.monotonic()-t,3))),flush=True)
    print('EXACT POLAR',len(files),'failed',fail,'seconds',round(time.monotonic()-st,3),file=sys.stderr,flush=True)
    assert fail==0
if __name__=='__main__':
    main(sys.argv[1:])

