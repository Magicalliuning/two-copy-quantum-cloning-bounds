"""Integer verification of a universal three-spin spectral phase inequality.
No symmetry assumption on the physical input and no numerical dependencies."""
from exact_physical_dual import upper_gamma,verify_matrix
from exact_projection import p0,bb,L0,S0
from itertools import product
from fractions import Fraction as Q
from math import factorial,lcm,comb,gcd
import json,sys
from pathlib import Path
if not __debug__: raise RuntimeError('run without -O')
g=upper_gamma()
unit=10**11;sc=8*10**22
flip=[(i%8)*8+i//8 for i in range(64)]
pop=[i.bit_count() for i in range(128)]
wt=[abs(pop[i//8]-pop[i%8]) for i in range(64)]
def pos(A):
    """Directed integer Schur elimination. Positive result implies PD.
    At each step the exact Schur complement dominates the computed one.
    """
    A=[row[:] for row in A]
    n=len(A)
    for i,row in enumerate(A):
        d=row[i]
        if d<=0:return False
        for j in range(i+1,n):
            b=row[j];R=A[j]
            if b:
                for k in range(j,n):R[k]-=(b*row[k])//d
            R[j]-=n-i
    return True
def posblocks(M):
    n=len(M);seen=set(range(n));dims=[]
    while seen:
        group=[seen.pop()]
        for i in group:
            take=[j for j in seen if M[i][j]]
            group+=take;seen.difference_update(take)
        assert pos([[M[i][j] for j in group] for i in group]),('multiplier',len(group))
        dims.append(len(group))
    return max(dims)
def herm(A,B):
    verify_matrix(A,64)
    assert len(B)==64 and all(len(z)==64 and all(type(b)==int for b in z) for z in B)
    assert all(B[i][j]==-B[j][i] for i,j in product(range(64),repeat=2))
    M=[r+[-v for v in s] for r,s in zip(A,B)]+[s+r for r,s in zip(A,B)]
    return posblocks(M)
def sym_realignment(A):
    # twice the symmetric part of the self-adjoint reshuffle
    return [[A[8*(i//8)+j//8][8*(i%8)+j%8]+A[8*(j//8)+i//8][8*(j%8)+i%8] for j in range(64)] for i in range(64)]
def fl(M):return [[M[i][j] for j in flip] for i in flip]
def sumat(A,B,f=1):return [[x+f*y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scaled(q,A):return [[q*x for x in row] for row in A]
def transpose(A):return list(map(list,zip(*A)))
def system(z,sign,err):
    p=z['L'];T=Q(z['T'],unit);af,cv,cm=[Q(v,10**6) for v in z['coef']]
    assert af>0 and err>=0
    ell=[sum(p[t*8+i][t*8+j] for t in range(4)) for i,j in product(range(8),repeat=2)]
    def to(a):
        assert a.denominator==1
        return int(a)
    def cost(i,j):
        r=sum(S0[a][i]*S0[a//2+2*(a%2)][j] for a in range(4))
        x=T*p0[i]*p0[j]/4-(af*g+(cv+2*cm)/4)*(p0[i]*bb[j]+bb[i]*p0[j])/4
        x-=sign*(af*r-cm*bb[i]*bb[j]/8)
        x-=Q(p0[i]*ell[j]+ell[i]*p0[j],4*unit)
        return to((x+err*(i==j))*sc)
    M=[[cost(i,j) for j in range(64)] for i in range(64)]
    Y=[[sc//(2*unit)*p[i%32][j%32] if i//32==j//32 else 0 for j in range(64)] for i in range(64)]
    out=[M,Y,fl(Y)];freq=[]
    for term in z['terms']:
        w=term['freq'];assert type(w)==int and 0<=w<=2000000
        def read(label):
            H=sumat(term['P'+label],term['Q'+label],sign)
            return scaled(-sc//(2*unit),sym_realignment(H))
        R,S=read('r'),read('i')
        assert R==fl(R) and S==scaled(-1,fl(S))
        if w==0:out[0]=sumat(out[0],R)
        else:out.extend([R,S]);freq.append(Q(w,10**6))
    assert out[0]==fl(out[0])
    for A in out:
        assert A==transpose(A)
        # This is checked for each coefficient, not imposed on a physical gate.
        for i,j in product(range(64),repeat=2):
            assert wt[i]==wt[j] or A[i][j]==0
            assert A[i][j]==(-1)**(pop[i]+pop[j])*A[63-i][63-j]
    return out,freq
def kernel(rows,n):
    A=[[Q(v) for v in r] for r in rows];piv=[]
    for j in range(n):
        i0=len(piv)
        s=next((i for i in range(i0,len(A)) if A[i][j]),None)
        if s is None:continue
        A[s],A[i0]=A[i0],A[s];d=A[i0][j];A[i0]=[t/d for t in A[i0]]
        for i in range(len(A)):
            if i!=i0 and A[i][j]:
                b=A[i][j];A[i]=[t-b*u for t,u in zip(A[i],A[i0])]
        piv.append(j)
    bas=[]
    for i in range(n):
        if i in piv:continue
        v=[Q(0)]*n;v[i]=Q(1)
        for j,c in enumerate(piv):v[c]=-A[j][i]
        d=lcm(*(x.denominator for x in v))
        bas.append([int(t*d) for t in v])
    return bas
def split(sgn,diag):
    # Diagonal E is Hermitian. Re is symmetric, Im skew. Other residual pairs annihilate p.
    K=[L0[1],L0[2]]
    if sgn==1 and diag:K.append([a-b for a,b in zip(L0[0],L0[3])])
    else:K.extend([L0[0],L0[3]])
    spaces=[]
    for w,par in product(range(4),[1,-1]):
        idx=[j for j in range(64) if wt[j]==w]
        n=len(idx);rows=[[r[i] for i in idx] for r in K]
        for i in idx:
            rows.append([int(i==j)-par*(-1)**pop[i]*int(i+j==63) for j in idx])
            if diag:rows.append([int(i==j)-sgn*int(i==flip[j]) for j in idx])
        G=kernel(rows,n)
        if G:spaces.append([[(j,t) for j,t in zip(idx,a) if t] for a in G])
    dense=[[dict(a).get(i,0) for i in range(64)] for H in spaces for a in H]
    eq=K.copy()
    if diag:eq += [[int(i==j)-sgn*int(i==flip[j]) for j in range(64)] for i in range(64)]
    assert all(sum(x*y for x,y in zip(r,a))==0 for r in eq for a in dense)
    assert len(dense)==len(kernel(eq,64))==((34 if sgn==1 else 27) if diag else 60)
    assert len(kernel(dense,64))==64-len(dense)
    assert all(sum(v*w for i,v in a for j,w in b if i==j)==0
               for k,A in enumerate(spaces) for B in spaces[:k] for a in A for b in B)
    return spaces
def pinch(A,H):
    return [[sum(a*b*A[i][j] for i,a in u for j,b in v) for u in H] for v in H]
def atzero(mats):
    M=sumat(sumat(mats[0],mats[1]),mats[2])
    for i in range(3,len(mats),2):M=sumat(M,mats[i])
    return M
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
def checks(path,err):
    z=_load_json_strict(path);assert type(z['unit']) is int and z['unit']==unit
    assert type(z['T'])==int and len(z['coef'])==3 and all(type(i)==int for i in z['coef'])
    verify_matrix(z['L'],32);m=posblocks(z['L'])
    for term in z['terms']:
        for tag in ['P','Q']:m=max(m,herm(term[tag+'r'],term[tag+'i']))
    print('multipliers PD max connected order',m,'T',Q(z['T'],unit),'coef',z['coef'],'err',err,flush=True)
    packets=[]
    for sign in [1,-1]:
        mats,freq=system(z,sign,err)
        diag=atzero(mats)
        for H in split(sign,True):assert pos(pinch(diag,H)),('diagonal',sign,len(H))
        off=split(sign,False)
        print('side',sign,'orders',list(map(len,off)),flush=True)
        for H in off:
            blocks=[pinch(A,H) for A in mats]
            assert pos(atzero(blocks)),('origin',sign,len(H))
            packets.append((sign,blocks))
    return packets,freq,Q(z['T'],unit)+8*err


# Uniform Bernstein enclosures for the exponential and trigonometric functions.
# Scalar arithmetic is fixed-point, directed outwards at scale 10^50.
U=10**50;DAY=28;DEG=28;ENL=10**11
def box(v):
    x=v*U;return x.__floor__(),-((-x).__floor__())
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def times(x,y):
    a=[i*j for i in x for j in y]
    return min(a)//U,-((-max(a))//U)
def shift(q,d):return q[0]//d,-((-q[1])//d)
def cs(z):
    assert 0<z<=2
    # Taylor remainders at 1 and z through degree 95.
    assert 3*U<factorial(96) and 2**96*U<factorial(96)
    ex=sum(Q(1,factorial(i)) for i in range(96))
    v0=sum((-1)**j*z**(2*j)/factorial(2*j) for j in range(48))
    v1=sum((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(48))
    return [plus(box(t),(-1,1)) for t in [ex,v0,v1]]
def powers(freq):
    one=(U,U);zero=(0,0)
    vals=[cs(v) for v in freq];assert vals
    Z=[one,one]+[u for _ in vals for u in [one,zero]]
    ep=vals[0][0];em=(U*U//ep[1],-((-U*U)//ep[0]))
    assert ep[1]<3*U and ep[0]*10>27*U
    out=[]
    for j in range(DAY+1):
        out.append(Z)
        w=[times(Z[0],ep),times(Z[1],em)]
        for i,(_,a,b) in enumerate(vals):
            c,d=Z[2+2*i:4+2*i]
            w.extend([plus(times(a,c),neg(times(b,d))),plus(times(b,c),times(a,d))])
        Z=w
    return out
bcden=lcm(*(comb(DEG,r) for r in range(DEG+1)))
def knots(j,di,w,freq):
    # Represent 1, exp(theta), exp(-theta), cos and sin and a constant identity penalty.
    one=(U,U);zero=(0,0)
    co=[w]
    for n in range(1,DEG+1):
        a,b,*rest=co[-1]
        v=[shift(a,n*2),shift(neg(b),n*2)]
        for i,z in enumerate(freq):
            c,d=rest[2*i:2*i+2]
            v.extend([shift(times(box(z),neg(d)),n*2),shift(times(box(z),c),n*2)])
        co.append(v)
    assert all(u-l<=10**22 for row in co for l,u in row)
    Z0=[[t[0]*di**n for t in row] for n,row in enumerate(co)]
    res=[]
    for i in range(DEG+1):
        ws=[comb(i,r)*(bcden//comb(DEG,r)) for r in range(i+1)]
        res.append([bcden*U]+[sum(a*v for a,v in zip(ws,y)) for y in zip(*Z0)]+[-bcden*U//ENL])
    return res
def half(block):
    a=block;P=[];Q0=[]
    for i in range(DEG+1):
        P.append([x<<(DEG-i) for x in a[0]])
        Q0.append([x<<(DEG-i) for x in a[-1]])
        if len(a)>1:a=[[x+y for x,y in zip(u,v)] for u,v in zip(a,a[1:])]
    return P,Q0[::-1]
def ok(mats,w):
    assert len(w)==len(mats)
    n=len(mats[0])
    v=list(zip(w,mats))
    A=[[sum(d*M[i][j] for d,M in v) for j in range(n)] for i in range(n)]
    return pos(A)
def certify(mats,K,level=0):
    if all(ok(mats,w) for w in K):return 1,level
    if level>=14:raise ArithmeticError('interval failed')
    p,q=half(K)
    a,h0=certify(mats,p,level+1);b,h1=certify(mats,q,level+1)
    return a+b,max(h0,h1)
def continuum(packets,freq):
    jets=powers(freq)
    corners=list(product([1,-1],repeat=2*len(freq)))
    known={}
    count=0;md=0;tot=0
    for m,(sign,M) in enumerate(packets):
        # Tail by dropping exp(-theta)Y' and using scalar cos/sin boxes.
        tail=next((q for q in range(4,DAY+1) if all(ok(M,[10**q,27**q,0]+[d*10**q for d in c]) for c in corners)),None)
        assert tail is not None,('tail',sign,m)
        n=len(M[0]);d=0;lvs=0
        M0=M+[[[sc*int(i==j) for j in range(n)] for i in range(n)]]
        for j in range(tail+1):
            # Each centered Taylor tail on |delta|<=1/2 is at most
            # 3 * (sum of absolute centered amplitudes)/(DEG+1)! per entry.
            amp=sum(max(abs(t) for row in H for t in row)*(max(abs(z) for z in jets[j][i]) if i<2 else U)
                    for i,H in enumerate(M[1:]))
            fmax=sum(max(abs(t) for row in H for t in row) for H in M[1:])
            assert n*(Q(3*amp,U*sc*factorial(DEG+1))+Q((DEG+1)*fmax,sc*10**28))<Q(1,ENL)
            for di in ([1] if j==0 else [-1] if j==tail else [1,-1]):
                if (j,di) not in known:known[j,di]=knots(j,di,jets[j],freq)
                try:z,t0=certify(M0,known[j,di])
                except ArithmeticError:
                    print('FAIL packet',m,'sign',sign,'order',n,'center',j,'direction',di,flush=True);raise
                d=max(d,t0);lvs+=z;tot+=1
        print('side',sign,'order',n,'tail',tail,'leaves',lvs,'depth',d,flush=True)
        count+=lvs*(DEG+1);md=max(md,d)
    print('continuum: top intervals',tot,'Bernstein PD',count,'tail corners',len(packets)*len(corners),'depth',md)
def main(path,err):
    packets,freq,val=checks(path,err)
    continuum(packets,freq)
    print('PASS verified uniform physical phase inequality, frequencies',list(map(str,freq)),'bound',val,'ceil 1e-7',-((-val*10**7).__floor__()))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    main(sys.argv[1],Q(sys.argv[2]))

