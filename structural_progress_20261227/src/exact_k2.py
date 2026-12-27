"""Integer verification for physical rank 2, arbitrary complex isometries.
No numerical libraries, solver, spin averaging, floating point or basis files.
"""
from exact_physical_dual import pd,upper_gamma,add,sparse_basis,tr,negtest
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys,json
def load_json_strict(path):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    return json.loads(Path(path).read_text(encoding='utf-8'),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
unit=10**12
den=4*10**18
g=upper_gamma()
assert den%g.denominator==0
gd=int(den*g)
L=[[] for j in range(4)]
V=[[] for j in range(4)]
bell=[0]*64
for i,j in product(range(2),repeat=2):
    for u in range(4):
        L[2*i+j].append(8*(4*i+u)+4*j+u)
        V[2*i+j].append(8*(4*i+u)+4*j+u//2+2*(u%2))
    for t in range(2):
        bell[8*(4*i+2*(1-i)+t)+4*j+2*(1-j)+t]=(-1)**(i+j)
p2=L[0]+L[3]
J=[64*(u+v*2)+b*8+a for u,v,a,b in product(range(2),range(2),range(8),range(8))]
assert all(J[J[i]]==i for i in range(256))
def checked_sparse(n,vals):
    M=[[0]*n for _ in range(n)]
    for i,j,w in vals:
        assert type(i)==type(j)==type(w)==int and 0<=i<=j<n and M[i][j]==0 and w!=0
        M[i][j]=M[j][i]=w
    return M
def connected(M,label):
    assert M==tr(M)
    # A simultaneous permutation gives exactly these diagonal blocks.
    left=set(range(len(M)));sizes=[]
    while left:
        i=left.pop();todo=[i]
        for a in todo:
            to=[j for j in left if M[a][j]]
            todo.extend(to);left.difference_update(to)
        sizes.append(len(todo))
        pd([[M[a][b] for b in todo] for a in todo],label,quiet=True)
    return max(sizes)
def basis(off):
    vec=[[int(j in row) for j in range(64)] for row in L]
    rows=[vec[1],vec[2]]+([vec[0],vec[3]] if off else [add(vec[0],vec[3],-1)])
    return [[(i,a) for i,a in enumerate(v) if a] for v in sparse_basis(rows)]
BD,BO=basis(False),basis(True)
subspaces=[]
for pair,bas in [([0,3],BD),([1,2],BO)]:
    subspaces.append([[(64*q+i,a) for i,a in v] for q in pair for v in bas])
def create(z,target=None,err=F(1,10**7),gap=False):
    l,h,t,c=(z[key] for key in ['left','right','target','scalar'])
    assert all(type(k)==int for k in (l,h,t,c)) and 0<=l<h<=1000 and c>=0
    if target is not None:t=target
    P,Q=[checked_sparse(256,k) for k in z['H']]
    W=[checked_sparse(8,k) for k in z['B']]
    assert len(W)==4
    big=max(connected(m,'multiplier') for m in [P,Q]+W)
    A=[[0]*256 for _ in range(256)]
    assert den%err.denominator==0
    for i in range(256):A[i][i]=int(den*err)
    # t(u+v) - f - c ((l+h)w - v - lh u) in unaveraged physical coordinates.
    for i,j in product(p2,repeat=2):
        A[i][j]+=10**6*t+c*l*h
        A[192+i][192+j]+=10**6*(t+c)
        A[i][192+j]-=1000*c*(l+h)
    for idx in (0,192):
        for a,b in product(p2,range(64)):A[idx+a][idx+b]-=(gd//2)*bell[b]
    for q,v in [(0,0),(3,3),(1,2),(2,1)]:
        for row in V:
            for i,j in product(row,repeat=2):A[64*q+i][64*v+j]-=den
    # Subtract the four 8x8 cone pairings (x1-l*x0) E^ii and (h*x0-x1) E^ii.
    for d,idx in enumerate([0,192]):
        low=W[2*d];up=W[2*d+1]
        for a,b in product(range(8),repeat=2):
            for i in p2:
                jj=idx+8*a+b
                A[i][jj]+=2000*(l*low[a][b]-h*up[a][b])
                A[192+i][jj]+=2000000*(-low[a][b]+up[a][b])
    # Adjoints of the two independent tensor-square Choi contractions.
    # Raw tuple (i,j,a,b;k,l,c,d) -> (i,k,a,c;j,l,b,d) and (j,k,b,c;i,l,a,d).
    for i,j,k,v in product(range(2),repeat=4):
        if (i+j+k+v)%2:continue
        u0=64*(2*i+j);u1=64*(2*k+v)
        a0=64*(2*i+k);a1=64*(2*j+v);b0=64*(2*j+k);b1=64*(2*i+v)
        for a,b,x,y in product(range(8),repeat=4):
            A[u0+8*a+b][u1+8*x+y]-=4000000*(P[a0+8*a+x][a1+8*b+y]+Q[b0+8*b+x][b1+8*a+y])
    if gap:
        # Also upper bound f + (1/50) [2u-r0-(1000/h)d+
        # (1000/l)(2v-r1)-d].  All factors now integral after scaling by l*h.
        assert l>=240
        A=[[a*l*h for a in row] for row in A]
        a0=den*l*h//50
        a1=den*20*h
        ac=den*l*(1000+h)//50
        for i,j in product(p2,repeat=2):
            A[i][j]-=a0//2
            A[192+i][192+j]-=a1//2
        for row in V:
            for i,j in product(row,repeat=2):
                A[i][j]+=a0
                A[192+i][192+j]+=a1
                A[64+i][64+j]+=ac
    def ell(i,j):
        return A[i][j]+A[j][i]+A[J[i]][J[j]]+A[J[j]][J[i]]
    for d,space in enumerate(subspaces):
        Z=[[sum(a*b*ell(i,j) for i,a in v for j,b in w) for w in space] for v in space]
        big=max(big,connected(Z,'rank2 slack '+str(d)))
    return F(t,unit)+8*err,big
def verify(path,full=True):
    obj=load_json_strict(path)
    assert obj['unit']==unit
    certs=obj['certs'];assert certs
    prev=0;best=F(0)
    for z in certs:
        if full:assert z['left']==prev
        val,big=create(z)
        prev=z['right'];best=max(best,val)
        print('interval',z['left'],prev,'per mille, upper',val,'max connected order',big,flush=True)
    if full:
        assert prev==1000 and best<F(5197042,10**6)
        print('rank at most two: exact upper',best,'ceiling in 1e-9',-((-best*10**9).__floor__()),flush=True)
        q=certs[0]
        negtest(lambda:create(q,5*unit))
        bad=dict(q,scalar=-1)
        negtest(lambda:create(bad))
        q['H'][0][0][2]=-unit
        negtest(lambda:create(q))
        print('PASS rank-two: complete interval cover, original-coordinate integer matrices, three tamper tests')
    return best
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    verify(sys.argv[1] if len(sys.argv)>1 else 'checks/k2.json','--partial' not in sys.argv)

