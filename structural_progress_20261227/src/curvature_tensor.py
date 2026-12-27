"""Exact 3-variable determinants for the sharp local curvature constant.
All records are recomputed when executed again. No solver needed."""
from pair_polynomial import matrices,split_primes,polymod,_load_json_strict
from fractions import Fraction as F
from pathlib import Path
from math import prod
import numpy as np
import ctypes as ct
import json,gzip,time,sys
if not __debug__:raise RuntimeError('run without -O')
JPATH=Path('checks/curvature_tensor.json.gz')
def parts():
    A=matrices(F(0));B=matrices(F(1))
    ans=[np.stack([a,b-a]) for a,b in zip(A,B)]
    # Parity z -> -z is conjugation by diag((-1)^popcount).
    omit={8*i+j for i in (1,6) for j in (1,6)}|{26,27,36,37}
    signs=np.array([(-1)**i.bit_count() for i in range(32) if i not in omit],np.int64)
    assert len(signs)==28
    for a in ans:
        assert abs(a).max()<10**6
        M=a*signs[None,None,None,:,None,None]*signs[None,None,None,None,:,None]
        M[:,:,1]*=-1
        assert np.array_equal(a,M)
        for i in range(2):
            assert np.array_equal(a[i],a[i].swapaxes(2,3))
    return ans
def height(A):
    t=abs(A)@np.array([1,8,64],np.int64)
    v=t.sum(axis=(0,1,2,4))
    assert len(v)==28 and max(v)<10**12
    return prod(map(int,v))
def evaluate(B,t,p):
    e=0
    for m in reversed(B):e=(e*t+m)%p
    return e
def compare(A,D,p,r,t,z,c):
    X=A@np.array([1,r,r*r%p],np.int64)
    X=evaluate(evaluate(evaluate(X%p,c,p),t,p),z,p)
    v=polymod(X,p)
    w=evaluate(evaluate(evaluate(D,t,p),z*z%p,p),c,p)
    assert int(w)==v,(p,r,t,z,c,w,v)
def residue(A,p,roots,native):
    ret=np.zeros((57,29,29,3),np.int64)
    for ind,r in enumerate(roots):
        B=np.ascontiguousarray((A@np.array([1,r,r*r%p],np.int64))%p,dtype=np.uint32)
        assert B.shape==(2,3,3,28,28)
        X=np.empty((57,29,29),np.uint32)
        assert native(B.ctypes.data,p,X.ctypes.data)==0
        assert np.all(X<p)
        X=X.astype(np.int64)
        for j in range(2):
            compare(A,X,p,r,77+ind*159+471*j,283+ind*331+95*j,49+ind*197+144*j)
        t,u=[q for q in roots if q!=r]
        b=pow((r-t)*(r-u),-1,p)
        coef=np.array([(t*u*b)%p,(-b*(t+u))%p,b],np.int64)
        ret=(ret+X[:,:,:,None]*coef)%p
    return ret
def check_slices(Z):
    for r in [F(0),F(1,25),F(1,21)]:
        fn=Path('checks/pair_det'+('_'+str(r).replace('/','_') if r else '')+'.json')
        if r==F(1,21) and not fn.exists():continue
        P=_load_json_strict(fn)
        ref=np.array(P['det'],object)
        assert not ref[:,:,1::2].any() and ref.shape==(2,57,57,3)
        T=Z[:,:,:,28,:].copy();d=1
        for j in range(27,-1,-1):
            d*=r.denominator
            T=T*r.numerator+Z[:,:,:,j,:]*d
        assert np.array_equal(T,ref[:,:,::2,:]),str(r)
        print('PASS complete determinant agreement at c',r,flush=True)
def load():
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    with gzip.open(JPATH,'rt',encoding='ascii') as fd:
        u=json.loads(fd.read(),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
    assert type(u) is dict and type(u['orders']) is list and all(type(v) is int for v in u['orders'])
    assert u['orders']==[57,29,29,3] and type(u['D']) is list and len(u['D'])==2
    a=np.array(u['D'],object);assert a.shape==(2,57,29,29,3)
    assert all(type(x)==int for x in a.ravel())
    return a
def main():
    st=time.monotonic()
    A=parts();B=max(map(height,A));print('height bits',B.bit_length(),'coefficientwise parity passed',flush=True)
    native=ct.CDLL('./bin/curvature_surface.so').tensor
    native.argtypes=[ct.c_void_p,ct.c_uint32,ct.c_void_p];native.restype=ct.c_int
    total=1;primes=[];Z=np.zeros((2,57,29,29,3),object)
    # Distinct split primes are already trial-divided in split_primes().
    for p,r in split_primes():
        assert total%p and p<10**9
        M=np.stack([residue(a,p,r,native) for a in A]).astype(object)
        Z+=((M-Z)*pow(total,-1,p)%p)*total
        primes.append([p,r]);total*=p
        print('prime',p,'bits',total.bit_length(),'seconds',round(time.monotonic()-st,1),flush=True)
        if total>2*B:break
    Z=np.where(Z>total//2,Z-total,Z)
    assert np.all(abs(Z)<=B)
    check_slices(Z)
    for h in Z:
        nz=np.nonzero(np.any(h!=0,axis=-1))
        print('support size',len(nz[0]),'degrees',[(int(min(v)),int(max(v))) for v in nz],flush=True)
    if JPATH.exists():assert np.array_equal(load(),Z)
    else:
        payload=dict(orders=[57,29,29,3],D=Z.tolist(),primes=primes,height=B)
        JPATH.write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode('ascii'),compresslevel=5,mtime=0))
        assert np.array_equal(load(),Z)
    print('PASS all trivariate coefficients reconstructed via',len(primes),'primes in',round(time.monotonic()-st,1),'seconds',flush=True)
if __name__=='__main__':
    assert __debug__
    main()

