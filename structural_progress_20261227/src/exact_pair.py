"""Zero-float verification of all cross-block second variations.
First generate and compare checks/pair_det.json with pair_polynomial.py.
Here only the stored determinant and original small matrices are needed.
"""
from pair_polynomial import matrices
from exact_cubic import zero,k,one,s,times,mul,sub,add,total
from exact_phase import pos
from fractions import Fraction as F
from math import comb,lcm
from pathlib import Path
import json,sys
import numpy as np
if not __debug__: raise RuntimeError('run without -O')
U=10**280
def cubic(q):return q**3-2*q*q*U-17*q*U*U+2*U**3
l=5*U;r=6*U
while r-l>1:
    m=(r+l)//2
    if cubic(m)<0:l=m
    else:r=m
assert cubic(l)<0<cubic(r)
def encl(y):
    a,b,c=y
    return (a*U*U+b*(l if b>=0 else r)*U+c*(l if c>=0 else r)**2,
            a*U*U+b*(r if b>=0 else l)*U+c*(r if c>=0 else l)**2)
def sign(y):
    if y==zero:return 0
    a,b=encl(y)
    assert a>0 or b<0
    return 1 if a>0 else -1
def pd_point(M,t,z):
    n=M.shape[2];assert n==28
    q=sum(M[i,j].astype(object)*t.numerator**i*t.denominator**(2-i)*z.numerator**j*z.denominator**(2-j) for i in range(3) for j in range(3))
    A=[];scale=10**50
    for i in range(n):
        a=[]
        for j in range(n):
            lo,hi=encl(tuple(map(int,q[i,j])))
            x=lo*scale//U**2
            assert hi*scale<=(x+2)*U**2
            a.append(x-int(i==j)*2*n)
        A.append(a)
    assert A==list(map(list,zip(*A))) and pos(A),(str(t),str(z))
def synthetic(A,d):
    q=A[-1]
    out=[q]
    for a in A[-2::-1]:
        q=[add(v,mul(d,b)) for v,b in zip(a,q)]
        out.append(q)
    if any(t!=zero for t in q):return None
    return out[-2::-1]
def factors(D):
    assert all(not any(u) for a in D for u in a[1::2])
    A=[[tuple(e) for e in row[::2]] for row in D]
    while not any(v!=zero for v in A[-1]):A.pop()
    print('t degree',len(A)-1,end=' ')
    ex=[]
    for d in (zero,k,times(F(1,2),s),one,times(-1,one),times(-1,k),times(F(-1,2),s)):
        m=0
        while (B:=synthetic(A,d)) is not None:
            m+=1;A=B
        ex.append(m)
    print('multiplicities at 0,k,1/k,1,-1,-k,-1/k',ex,flush=True)
    assert all(i%2==0 for i in ex)
    d=lcm(*(x.denominator for a in A for v in a for x in v))
    return [[tuple(int(x*d) for x in v) for v in a] for a in A],ex
def bern(A):
    n=len(A)-1;h=lcm(*(comb(n,r) for r in range(n+1)))
    return [[total(times(comb(i,j)*(h//comb(n,j)),A[j][a]) for j in range(i+1)) for a in range(len(A[0]))] for i in range(n+1)]
def tr(A):return list(map(list,zip(*A)))
def half(A):
    n=len(A)-1
    v=[];w=[]
    for i in range(n+1):
        v.append([times(1<<(n-i),a) for a in A[0]])
        w.append([times(1<<(n-i),a) for a in A[-1]])
        A=[[add(u,z) for u,z in zip(x,y)] for x,y in zip(A,A[1:])]
    return v,w[::-1]
def check(A,bounds=(True,True,True,True),depth=0):
    left,right,down,up=bounds
    q=[[sign(z) for z in a] for a in A]
    if min(map(min,q))>=0:
        assert max(map(max,q))>0
        assert left or max(q[0])>0
        assert right or max(q[-1])>0
        assert down or max(tr(q)[0])>0
        assert up or max(tr(q)[-1])>0
        for col,side in [(0,left),(-1,right)]:
            for row,edge in [(0,down),(-1,up)]:
                assert side or edge or q[col][row]>0
        return 1,depth,sum(x.count(0) for x in q)
    assert depth<=14,(depth,min(map(min,q)))
    a,b=half(A)
    u=check(tr(a),(down,up,left,False),depth+1)
    v=check(tr(b),(down,up,False,right),depth+1)
    return u[0]+v[0],max(u[1],v[1]),u[2]+v[2]
def certify(d,M):
    A,ex=factors(d)
    print('quotient degrees',len(A)-1,len(A[0])-1,flush=True)
    for sg in [1,-1]:
        H=[[times(sg**j,e) for e in a] for j,a in enumerate(A)]
        B=tr(bern(tr(bern(H))))
        print('t sign',sg,'(leaves,depth,zeros)',check(B),flush=True)
        zeros=[(i,j) for i,row in enumerate(B) for j,v in enumerate(row) if v==zero]
        print('Bernstein zero positions',zeros,'shape',len(B),len(B[0]),flush=True)
        assert all(sign(v)>=0 for row in B for v in row)
        if zeros:
            assert sg==-1
            assert all((i,j) not in zeros for i,j in ((0,0),(0,len(B[0])-1),(len(B)-1,len(B[0])-1)))
            assert any(v!=zero for v in B[-1][1:])
        for t in [F(1,4),F(1,2)]:pd_point(M,sg*t,F(1,2))
    assert F(1,4)<2/F(6)<2/F(5)<F(1,2)
    print('sample PD points 4, order 28')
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
    jpath=Path('checks/pair_det'+('_'+str(q).replace('/','_') if q else '')+'.json')
    raw=_load_json_strict(jpath)
    if 'loss' in raw and type(raw['loss']) is not str: raise ValueError('loss must be str')
    assert F(raw.get('loss',0))==q
    _check_det_ints(raw['det'])
    print('m0 penalty',q)
    D=raw['det']
    assert len(D)==2
    for i,M in enumerate(matrices(q)):
        print('sector',1-2*i,flush=True)
        certify(D[i],M)
    print('PASS no negative second variation between cubic blocks, both signs, all angles and weights')

