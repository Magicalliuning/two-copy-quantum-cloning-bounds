"""Exact (Fraction only) finite verification of the monomial/block-monomial lemma.
All 36^2 ordered types are checked, without a quotient by permutations.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from pathlib import Path
from copy import deepcopy
import sys, json
D='DZPNHM'
# Each descriptor is (u xor i, v xor i, j xor i). The first bit tests failure.
ports={'D':(0,0,0),'Z':(1,1,0),'P':(0,1,0),'N':(1,0,0),'H':(0,1,1),'M':(1,0,1)}
types=[''.join(x) for x in product(D,repeat=2)]
p=lambda t:t**3-2*t**2-17*t+2
den=10**32
left,right=5*den,6*den
while right-left>1:
    mid=(left+right)//2
    if p(F(mid,den))<0:left=mid
    else:right=mid
lo,hi=F(left,den),F(right,den)

assert p(lo)<0<p(hi) and 5<lo<hi<6
# Root monotonicity is immediate for t>=5.
gamma_hi=4/(lo-1);kappa_hi=2/lo;invk_hi=hi/2
T=[
 [5212,5500,5235,5532,6300,5500],
 [5500,5500,5500,5500,5500,5500]]
V=[
 [ 6766,10000,10000, 4435,10250,10000],
 [10000,10000,10000,10000,10000,10000],
 [ 5567,10000, 7846, 4592,10000,10000],
 [ 6583,10000, 7568, 4252, 8350,10000],
 [10500,10000,10000, 7450,17400,10000],
 [10000,10000,10000,10000,10000,10000]]
def tau(x,y,tab=T):
    return F(tab[D.index(x)][D.index(y)],10000)
def vt(x,y,tab=V):
    return F(tab[D.index(x)][D.index(y)],10000)
def rev(x):
    u,v,q=ports[x]
    return next(c for c in D if ports[c]==(v^q,u^q,q))
def term(a,b,i,j,T=T):
    x,y=a[i],b[j]
    if x=='P' and y=='P':return kappa_hi
    if x=='N' and y=='N':return invk_hi
    if y in 'DZ':x,y,a,i=y,x,b,j
    if x in 'DZ' and y in 'PN':
        z=tau(x,a[1-i],T)
        return z if y=='P' else 1/z
    return F(1)
def vterm(a,b,i,V=V):
    x=a[i]
    if ports[x][0]:return F(0)
    if x=='D':w=vt(b[i],b[1-i],V)
    else:w=1/vt(b[1-i],b[i],V)
    return (1+w)/2
def bounds(a,b,T=T,V=V):
    t=F(0)
    for i,j in product(range(2),repeat=2):
        if (ports[a[i]][2]==i^j and ports[b[j]][2]==i^j):
            t+=term(a,b,i,j,T)
    q=sum((vterm(a,b,i,V)+vterm(b,a,i,V) for i in (0,1)),F(0))
    return t,q
def row(a,b,T=T,V=V):
    t,q=bounds(a,b,T,V)
    return t+gamma_hi*q
eq={('DP','DP'),('PD','PD'),('NN','NN')}
def check(T=T,V=V,printrows=False):
    for M in (T,V):
        for w in sum(M,[]):assert type(w)==int and w>0
    # Verify all allowed local reversals: at a fixed port the whole type stays put.
    assert {c:rev(c) for c in D}==dict(zip(D,'DZNPHM'))
    rc=vc=0
    for a,b in product(types,repeat=2):
        for i,j in product((0,1),repeat=2):
            x,y=a[i],b[j]
            if (i^j)!=ports[x][2] or (i^j)!=ports[y][2]:continue
            for aa in ([a] if x in 'DZ' else [c for c in types if c[j]==rev(x)]):
                for bb in ([b] if y in 'DZ' else [c for c in types if c[i]==rev(y)]):
                    if x==y and x in 'PN':
                        assert (rev(x),rev(y))==(('N','N') if x=='P' else ('P','P'))
                    else:assert term(a,b,i,j,T)*term(aa,bb,j,i,T)==1
                    rc+=1
        for i in (0,1):
            x=a[i]
            if x not in 'DPH':continue
            for aa in types:
                y=aa[1-i]
                if not ((x=='D' and y in 'PH') or (x in 'PH' and y=='D')):continue
                assert (2*vterm(a,b,i,V)-1)*(2*vterm(aa,b,1-i,V)-1)==1
                vc+=1
    # For DP/DP and PD/PD the exact row is 1 + kappa + 4 gamma.
    # (s-1)^2 s - 2(s-1) -16s = p(s).  NN/NN gives 2/kappa=s.
    assert [t**3-2*t**2-17*t+2-((t-1)**2*t-2*(t-1)-16*t) for t in range(4)]==[0]*4
    for a,b in eq:
        assert bounds(a,b,T,V)==((2*invk_hi,F(0)) if a=='NN' else (1+kappa_hi,F(4)))
    assert vt('D','P',V)==1
    margins=[(lo-row(a,b,T,V),a,b) for a,b in product(types,repeat=2) if (a,b) not in eq]
    if printrows:
        print('exact root bracket',lo,hi,'p sign',p(lo)<0<p(hi))
        print('reversals R,V',rc,vc)
        print('strict',len(margins),'equalities',sorted(eq),'total',len(margins)+len(eq))
        print('least margin lower bound',min(margins),'floor in millionths',int(min(margins)[0]*10**6//1))
        print('violating rows',[(a,b) for v,a,b in margins if v<=0][:25])
    assert len(margins)==1293 and min(margins)[0]>F(1,1000)
    return True
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    check(printrows=True)
    for label,t,a,b,v in [('bad DD',1,0,0,10000),('disturb exact row',1,0,2,9999),('invert T',0,0,0,19000)]:
        tabs=[deepcopy(T),deepcopy(V)]
        tabs[t][a][b]=v
        margins=[lo-row(x,y,*tabs) for x,y in product(types,repeat=2) if (x,y) not in eq]
        assert min(margins)<F(1,1000) or vt('D','P',tabs[1])!=1
        print('tamper rejected:',label)
    print('PASS all rational tests')
