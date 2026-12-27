"""All-integer/Fraction proof of a limitation on a stronger unsigned inequality.
This is NOT a violation of f<=s. Also certifies the full Bell operator value
for this one real gate from below and above using explicit integer columns.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import lcm
from copy import deepcopy
import json
from exact_phase import pos
from port_certificate import lo,hi
from exact_physical_dual import dot,mm,tr,plus,eye
if not __debug__: raise RuntimeError('run without -O')
n=16;m=8;p=4;I=eye(n)
def norm2(A):return sum(dot(a,a) for a in A)
def matrix(A,n):
    assert len(A)==n and all(len(row)==n and all(type(v)==int for v in row) for row in A)
def build(z):
    assert z['m']==m and type(z['den'])==int and z['den']>0
    D=z['den'];H=z['J'];O=z['O'];Y=z['Y']
    matrix(H,n);matrix(O,n);matrix(Y,m)
    assert H==[[-x for x in r] for r in tr(H)] and mm(O,tr(O))==I and Y==tr(Y)
    M=[[D*x for x in a] for a in I]
    T=[list(map(Q,a+b)) for a,b in zip(plus(M,H),mm(plus(M,H,-1),O))]
    for i in range(n):
        assert T[i][i]
        T[i]=[v/T[i][i] for v in T[i]]
        for j in range(n):
            if i!=j and T[j][i]:
                b=T[j][i];T[j]=[v-b*w for v,w in zip(T[j],T[i])]
    E=lcm(*(v.denominator for a in T for v in a[n:]))
    A=[[int(v*E) for v in a[n:]] for a in T]
    assert mm(A,tr(A))==[[E**2*i for i in row] for row in I]
    assert mm(plus(M,H),A)==[[E*x for x in a] for a in mm(plus(M,H,-1),O)]
    return A,Y,E
def scores(A,Y,E):
    B=[A[4*(2*(u//4%2)+u//8)+u%4] for u in range(n)]
    R=mm(tr(A),B);r0=0;d=norm2(Y)
    for g in (0,1):
        for h in (0,1):
            L=mm([v[m*h:m*h+m] for v in R[m*g:m*g+m]],Y)
            r0+=sum(dot(v,w) for v,w in zip(L,tr(L)))
    K=[[A[i][j]+A[m+i][m+j] for j in range(m)] for i in range(m)]
    T=mm(K,Y)
    v=Q(norm2(T),4*E**2*d);a=Q(norm2(mm(T,tr(K))),16*E**4*d)
    r=Q(r0,E**4*d);m0=2*(v-a)
    return B,r,v,m0
def compact(v,places=15):
    q=10**places;w=(v*q).__floor__()
    return str(w//q)+'.'+str(w%q).rjust(places,'0')
def limits(A,Y,E):
    B,r,v,m0=scores(A,Y,E)
    assert Q(14,1000)<m0<Q(15,1000)
    low=r+16*v/(hi-1);high=r+16*v/(lo-1)
    a=(lo-high)/m0;b=(hi-low)/m0
    assert Q(4198711,10**8)<a<b<Q(4198712,10**8)
    assert high<lo and low+Q(42,1000)*m0>hi
    return B,r,v,m0,low,high,a,b
def bell(A,B,Y,E,r,v):
    # Four test columns, each of length N=1024, scaled by 2*E^2.
    N=4*n*n
    def id2(q,u,w):return (q*n+u)*n+w
    ends=[]
    for e in [0,1]:
        for bit in range(4):
            for i in range(p):
                for j in range(p):
                    ends.append([id2(q,p*(bit if e else q)+i,p*(q if e else bit)+j) for q in range(4)])
    assert len(ends)==128 and len(set(sum(ends[:64],[])))==256
    def mixed(U,V,reversed_bits):
        return [[U[i][m*(b if reversed_bits else a)+g]*V[j][m*(a if reversed_bits else b)+h]
                for a in (0,1) for b in (0,1) for i in range(n) for j in range(n)]
                for g in range(m) for h in range(m)]
    D=mixed(A,B,False);F=mixed(B,A,True)
    X=sum(Y,[]);d=norm2(Y)
    def lift(T):return [dot(row,X) for row in zip(*T)]
    hp,hq=lift(D),lift(F)
    assert len(hp)==len(hq)==N
    assert dot(hp,hp)==dot(hq,hq)==4*E**4*d
    p_r=Q(dot(hp,hq),E**4*d)
    p_v=Q(sum(sum(h[i] for i in J)**2 for J in ends for h in [hp,hq]),16*E**4*d)
    assert (p_r,p_v)==(r,v)
    print('explicit physical N=1024 mixed r and v agree exactly; integer column norm holds',flush=True)
    # Four 64-column isometries. Their diagonal Gram blocks equal
    # 4*E^4 I by the already checked A^T A=B^T B=E^2 I.
    K=[[4*E**4*int(i==j) for i in range(256)] for j in range(256)]
    for i in range(64):
        for j in range(64):
            K[i][64+j]=K[64+j][i]=E**4*len(set(ends[i]).intersection(ends[64+j]))
            K[128+i][192+j]=K[192+j][128+i]=sum(x*y for x,y in zip(D[i],F[j]))
    for i,J in enumerate(ends):
        for j,X in enumerate(D+F):
            K[i][128+j]=K[128+j][i]=E**2*sum(X[a] for a in J)
    assert K==tr(K)
    return K,16*E**4
def bound(K,d,z):
    assert type(z['lower'])==type(z['upper'])==int
    a,b=Q(z['lower'],10**12),Q(z['upper'],10**12)
    assert a<b<(4+lo)/16 and b-a<=Q(6,10**12)
    y=z['ray'];assert len(y)==256 and all(type(q)==int for q in y)
    lam=Q(sum(y[i]*dot(K[i],y) for i in range(256)),d*dot(y,y))
    assert a<lam<b
    assert pos([[int(i==j)*d*b.numerator-w*b.denominator for j,w in enumerate(row)] for i,row in enumerate(K)])
    print('physical W lower',compact(a,12),'upper',compact(b,12),'Gram order 256 PD upper, full-space dimension 1024',flush=True)
def reject(fun,name):
    try:fun()
    except (AssertionError,ZeroDivisionError):print('tamper rejected',name,flush=True)
    else:raise RuntimeError('tamper accepted '+name)
def solve(z):
    A,Y,E=build(z);B,r,v,m0,a,b,c,d=limits(A,Y,E)
    print('Cayley denominator bits',E.bit_length(),'exact orthogonality and symmetry',flush=True)
    for label,val in [('r',r),('v',v),('m0',m0),('f lower',a),('f upper',b),('ratio lower',c),('ratio upper',d)]:
        print('floor(1e15)',label,compact(val),flush=True)
    K,norm=bell(A,B,Y,E,r,v)
    bound(K,norm,z)
    for key in ['O','Y','J']:
        a0=deepcopy(z);a0[key][0][1]+=1
        reject(lambda: build(a0),key)
    z0=deepcopy(z);z0['J']=[[0]*n for _ in range(n)]
    reject(lambda:limits(*build(z0)),'replace skew chart by zero preserving orthogonality')
    z0=deepcopy(z);z0['ray']=[1]+[0]*255
    reject(lambda:bound(K,norm,z0),'Rayleigh direction')
    z0=deepcopy(z);z0['upper']=z0['lower']-1
    reject(lambda:bound(K,norm,z0),'claimed upper')
    print('PASS unsigned f<s but f+0.042*m0>s, six negative controls')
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
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    solve(_load_json_strict('checks/ratio_chart.json'))

