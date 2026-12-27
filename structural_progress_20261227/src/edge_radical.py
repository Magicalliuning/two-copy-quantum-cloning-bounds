"""Check a small exact equation for the critical constant via Euclidean gcd.
The norm factor was suggested by symbolic factorization, which is not used here."""
from exact_curvature import polygcd,sign_at,sgn_bound,derivative
from pair_polynomial import _load_json_strict
from fractions import Fraction as F
from pathlib import Path
from math import gcd,isqrt
if not __debug__:raise RuntimeError('run without -O')
f=[-839168,16591296,7015080,-5769166,-240365,56688,1639]
def monic(P,p):
    P=[v%p for v in P]
    while P and P[-1]==0:P.pop()
    if not P:return []
    return [i*pow(P[-1],-1,p)%p for i in P]
def mod(P,G,p):
    assert G and G[-1]==1
    P=P[:]
    while len(P)>=len(G):
        i=len(P)-len(G);a=P[-1]
        for j,u in enumerate(G):P[i+j]=(P[i+j]-a*u)%p
        P.pop()
    while P and not P[-1]:P.pop()
    return P
def hcf(P,G,p):
    P,G=monic(P,p),monic(G,p)
    while G:P,G=G,monic(mod(P,G,p),p)
    return P
def check_field(p):
    poly=monic(f,p)
    if len(poly)!=7:return False
    def times(U,V):
        W=[0]*(len(U)+len(V))
        for i,x in enumerate(U):
            for j,y in enumerate(V):W[i+j]=(W[i+j]+x*y)%p
        return mod(W,poly,p)
    z=[0,1]
    for k in range(1,4):
        y=[1];m=p
        while m:
            if m%2:y=times(y,z)
            z=times(z,z);m//=2
        z=y
        v=y+[0,0];v[1]-=1
        if hcf(poly,v,p)!=[1]:return False
    return True
def main():
    x=_load_json_strict(Path('checks/curvature_root.json'))
    P=[tuple(v) for v in x['root_polynomial']]
    lo,hi=map(F,x['interval'])
    assert F(1,21)<lo<hi<F(1,20)
    R=[(i,0,0) for i in f]
    assert sign_at(R,lo)<0<sign_at(R,hi)
    assert sgn_bound(derivative(R),F(1,21),F(1,20))>0
    Q=polygcd(P,R)
    print('gcd in Q(s) coefficients low to high',Q,flush=True)
    assert len(Q)==3 and sign_at(Q,lo)*sign_at(Q,hi)<0
    assert Q==[(580206,67199,-34419),(-42286,-977,1898),(-1639,0,0)]
    assert sgn_bound(derivative(Q),lo,hi)>0
    assert sgn_bound(derivative(P),lo,hi)<0
    for p in range(2,1000):
        if all(p%i for i in range(2,isqrt(p)+1)) and check_field(p):
            print('irreducible reduction prime',p,'no irreducible factor of degree 1,2,3',flush=True)
            break
    else:raise AssertionError('no irreducible prime')
    print('PASS isolated sextic root and its quadratic equation over Q(s)')
if __name__=='__main__':main()

