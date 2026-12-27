"""Independent zero-float original-coordinate verification of the transmission
projection inequality. Requires only Python standard library and slot sources.
All PSD matrices are checked by fraction-free Schur steps in Z[s]."""
from split_field import *
from exact_phase import _load_json_strict
from exact_projection import p0,bb,L0,S0
from itertools import product
from pathlib import Path
import copy,sys
if not __debug__:raise RuntimeError('run without -O')
def mat(A,n):
    assert type(A)==list and len(A)==3
    for B in A:
        assert type(B)==list and len(B)==n
        for r in B:assert type(r)==list and len(r)==n and all(type(v)==int for v in r)
    M=[[tuple(a[i][j] for a in A) for j in range(n)] for i in range(n)]
    assert M==transpose(M)
    return M
def tensors():
    D=[bb[8*i:8*i+8] for i in range(8)]
    E=[[2*(i==j)-D[i][j] for j in range(8)] for i in range(8)]
    def mm(A,B):
        return [[ip(r,c) for c in transpose(B)] for r in A]
    assert mm(D,D)==[[2*x for x in r] for r in D]
    assert mm(E,D)==[[0]*8 for _ in range(8)]
    extra=[]
    for z in (L0[1],L0[2],[x-y for x,y in zip(L0[0],L0[3])]):
        Z=[z[8*i:8*i+8] for i in range(8)]
        assert not any(sum(mm(mm(D,Z),D),[]))
        for A,B in product((D,E),repeat=2):extra.append(sum(mm(mm(A,Z),B),[]))
    plus0=kernel(extra);minus0=kernel(extra+[p0])
    assert [len(plus0),len(minus0)]==[55,54]
    assert all(not ip(z,u) for z in minus0 for u in L0)
    return D,E,plus0,minus0
def verify_cross(X,D,E):
    # Verify PH X PH = (I-PH) X (I-PH) = 0 on the first 8 index.
    for T in (D,E):
        D0=[[(i,t) for i,t in enumerate(v) if t] for v in T]
        for a,b in product(range(8),repeat=2):
            for i,j in product(range(8),repeat=2):
                assert total(times(x*y,X[8*r+i][8*c+j]) for r,x in D0[a] for c,y in D0[b])==O
def realign(M):
    return [[M[8*(i//8)+j//8][8*(i%8)+j%8] for j in range(64)] for i in range(64)]
def check(z,verbose=True):
    assert set(z)=={'den','eta','P','Q','L','U','X'}
    d=z['den'];assert type(d)==int and d>0
    assert type(z['eta'])==list and len(z['eta'])==2 and all(type(a)==int for a in z['eta'])
    en,ed=z['eta'];assert en>0 and ed>0
    # Work throughout with integer scale d*ed.
    P,H,L,X=[scale(mat(z[k0],n),ed) for k0,n in (('P',64),('Q',64),('L',32),('X',64))]
    assert type(z['U'])==list and len(z['U'])==3 and all(len(q)==2 for q in z['U'])
    U=[scale(mat([q[j] for q in z['U']],64),ed) for j in range(2)]
    D,E,*basis=tensors()
    verify_cross(X,D,E)
    if verbose:print('denominator bits',d.bit_length(),'eta',Q(en,ed),'high/low annihilators checked, dimensions',list(map(len,basis)),flush=True)
    ranks={}
    def verify(M,name):ranks[name]=psd(M,name,verbose)
    verify(P,'P');verify(H,'Q');verify(L,'L')
    ell=[total(L[8*r+i][8*r+j] for r in range(4)) for i,j in product(range(8),repeat=2)]
    Y=[[add(X[i][j],L[i%32][j%32] if i//32==j//32 else O) for j in range(64)] for i in range(64)]
    F=[8*(i%8)+i//8 for i in range(64)]
    for idx,sign0 in enumerate([1,-1]):
        a='pm'[idx];N=basis[idx];V=U[idx]
        verify(cp(plus(Y,V),N),'U'+a+'p')
        verify(cp(plus(Y,V,-1),N),'U'+a+'m')
        M=realign(plus(P,H,sign0))
        # Entries of 16*d*ed times raw slack for f+eta*m_0.
        def entry(i,j):
            r=sum(S0[t][i]*S0[(t%2)*2+t//2][j] for t in range(4))
            v=p0[i]*bb[j]+bb[i]*p0[j]
            return total((
                times(4*d*ed*p0[i]*p0[j],s),
                times(-d*ed*v,g4),
                times(d*(-2*en*v-16*ed*sign0*r+2*sign0*en*bb[i]*bb[j]),I),
                times(-4*p0[i],ell[j]),times(-4*p0[j],ell[i]),
                times(-16,M[i][j]),times(16,V[i][F[j]])))
        A=[[entry(i,j) for j in range(64)] for i in range(64)]
        A=plus(A,transpose(A))
        B=[[add(A[i][j],A[F[i]][F[j]]) for j in range(64)] for i in range(64)]
        verify(cp(B,N),'K'+a)
    if verbose:print('PASS f +',Q(en,ed),'m0 <= s at projective transmission, ranks',ranks,flush=True)
    return ranks
def tamper(z):
    for i,fn in enumerate((
        lambda u:u['P'][0][0].__setitem__(0,-1000*u['den']),
        lambda u:u['X'][0][0].__setitem__(0,u['X'][0][0][0]+1),
        lambda u:u['L'][0][0].__setitem__(0,-1000*u['den']),
        lambda u:u.update(eta=[1000,1]),
        lambda u:u.update(den=2*u['den']))):
        q=copy.deepcopy(z);fn(q)
        try:check(q,False)
        except AssertionError:print('tamper rejected',i,flush=True)
        else:raise AssertionError(('tamper accepted',i))
    print('PASS five tamper checks',flush=True)
if __name__=='__main__':
    basis_test()
    d=_load_json_strict(sys.argv[1])
    check(d)
    if '--tamper' in sys.argv[2:]:tamper(d)

