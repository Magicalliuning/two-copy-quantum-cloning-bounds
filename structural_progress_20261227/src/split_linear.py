"""Small exact nonsingular linear system. Modular lifting is used only to guess
a rational point, accepted solely after direct equality over the integers."""
import numpy as np
from math import isqrt,lcm,gcd
def inverse(A,p):
    H=np.column_stack((A%p,np.eye(len(A),dtype=np.int64)))
    for i in range(len(H)):
        ids=np.flatnonzero(H[i:,i])
        if not len(ids):raise ZeroDivisionError
        j=i+int(ids[0])
        if j!=i:H[[i,j]]=H[[j,i]]
        H[i,i:]=H[i,i:]*pow(int(H[i,i]),-1,p)%p
        rows=np.flatnonzero(H[:,i]);rows=rows[rows!=i]
        if len(rows):
            H[rows,i:]=(H[rows,i:]-H[rows,i,None]*H[i,i:])%p
    assert np.array_equal(H[:,:len(A)],np.eye(len(A),dtype=np.int64))
    return H[:,len(A):]
def approximant(q,m,a):
    u,v=m,q
    r,s=0,1
    while v>a:
        t=u//v
        u,v,r,s=v,u-t*v,s,r-t*s
    if s<0:s,v=-s,-v
    if s<1 or s>a or (v-s*q)%m or gcd(v,s)!=1:raise ValueError
    return v,s
def solve(A,b):
    assert A.dtype==np.int64 and A.ndim==2 and len(A)==len(A.T) and len(b)==len(A)
    for p in [1000003,1000033,1000037,1000039]:
        try:B=inverse(A,p)
        except (ZeroDivisionError,ValueError):continue
        break
    else:raise ArithmeticError('no nonsingular prime')
    assert len(A)*p*max(p,int(abs(A).max()))<2**62
    assert np.array_equal((A@B)%p,np.eye(len(A),dtype=np.int64))
    u=np.zeros(len(A),dtype=object);m=1;res=np.array(b,dtype=object)
    C=A.astype(object)
    for n in range(1,151):
        v=(B@np.array(res%p,dtype=np.int64))%p
        u+=m*v.astype(object);m*=p
        res-=A@v
        assert not np.any(res%p)
        res//=p
        if n%4:continue
        h=isqrt(m//2)
        try:rat=[approximant(a,m,h) for a in u]
        except ValueError:continue
        d=lcm(*(e for a,e in rat))
        if d.bit_length()>m.bit_length():continue
        w=np.array([a*(d//e) for a,e in rat],dtype=object)
        if np.array_equal(C@w,b*d):
            print('direct verified integer solution',len(A),'rounds',n,'bits',d.bit_length(),flush=True)
            return w,d
    raise ArithmeticError('rational point not reconstructed')

