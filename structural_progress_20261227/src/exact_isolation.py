"""Algebraic isolation of the universal one-column leakage coefficient and
rational bounds on the constants for the arbitrary-completion local result.
"""
from fractions import Fraction as F
from rank1 import bisect,lo,hi,number,gl,gh
def val(l):
    L=gl/(1-l);H=gh/(1-l)
    assert 0<L<H and H*H<2
    a=bisect(L)[0];b=bisect(H)[1]
    def fun(g,t,u):return 2*l+2*(1-l)*(g+t+g*g/16*(1/(u-1)+3/u))
    return fun(L,a,b),fun(H,b,a)
def root():
    a,b=F(240967,10**6),F(240968,10**6)
    assert val(a)[1]<lo<hi<val(b)[0]
    print('at 0.240967, excess slack >',number(lo-val(a)[1],16))
    for t in range(58):
        x=(a+b)/2
        u,v=val(x)
        if v<lo:a=x
        elif u>hi:b=x
        else:raise ArithmeticError
    print('leakage coefficient lambda:',number(a,19),'< lambda <',number(b,19,True))
    print('minimal second/first singular-value ratio for top eigenvector >=s, at least',number(a,19))
    print('first singular-value squared, upper bound',number(1/(1+a*a),15,True))
def radius():
    delta=F(1,10**9);b=641*delta
    assert 16*b*b<4*delta
    assert 3*b*b < b and 4*b*b < b
    assert 1776+4*gh*156 < 2500
    # 8Q gap before accounting for completion. Subsequent scaling has |u|<=80 delta.
    c=F(3,40)-10000*b
    assert c>F(68,1000)
    # k>2/hi, W_a difference and support rotations.
    fac2=2*(4+(2*hi)**2)
    assert fac2<16**2
    lam=c*(1-160*delta)/16**2
    assert lam>F(1,4000)
    assert 2*(1+delta)*F(1,10000)<F(1,4000)
    assert 1+delta<2
    print('Brouwer margin',4*delta-16*b*b,'coercivity >',F(68,1000))
    print('support rotation factor squared <',number(fac2,13,True))
    print('leakage coefficient in local deficit >',number(lam,15))
    print('PASS rational local and rank-isolation constants')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    root();radius()
