"""Bounds from separating the Hermitian part of each K*L_j. Rational only."""
from port_certificate import lo,hi
from math import isqrt
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('run without -O')
def up(v):
    assert v>=0
    return Q(1+isqrt(int(10**24*v)),10**12)
def show(key,v):
    y=1+int(10**9*v)
    print(key,'<',str(y//10**9)+'.'+str(y%10**9).rjust(9,'0'))
def main():
    e=Q(89,500);g=4/(hi-1);gh=4/(lo-1)
    d=4*g+2*e
    t=Q('0.65954068');v=Q('0.88677');m=Q('0.17608')
    def bound(a,c):
        assert a>c>0 and 2*a+8-c>0
        return up(a*a+(2*a+8-c)*(4*t-c*v)+6*c)/2
    assert 2*lo-2>8*gh and 2*lo-2>4*gh+2*e
    nc=bound(4*(hi-1)-2*d,8*g-4*e);nd=bound(4*(hi-1),8*g+4*e)
    r=Q(27,20);z=up(Q(3))
    a=z*(nc*r+nd/r);b=2*z*nd
    u0=hi-Q(1,2)-4*g;u1=2*hi-1-d;u2=hi-Q(1,2)
    assert 2*lo-1>4*gh+2*e and lo-Q(1,2)>4*gh
    C=3*(u0*r*r+u1+u2/(r*r))
    D=3*(2*u1*r+4*u2/r)
    F=12*u2
    for k,x in [('n_NC',nc),('n_N',nd),('A',a),('B',b),('C',C),('D',D),('F',F),('linear combined',a+b),('quadratic combined',C+D+F)]:show(k,x)
    print('integer ceilings below use multiples of 1/100')
    a,b,C,D,F=[Q(1+int(100*x),100) for x in [a,b,C,D,F]]
    print('ceilings',*[int(100*x) for x in (a,b,C,D,F)])
    for r in [Q(0),Q(1,4),Q(1,2),Q(3,4),Q(1)]:
        A=a+r*b;B=C+D*r+F*r*r
        n=next(n for n in range(1,500) if A/n+B*m/(n*n)<e)
        print('ratio',r,'denominator',n,'moments',A,B,'integer test',int(10**9*(e-A/n-B*m/(n*n))),flush=True)
    print('PASS separated completion thresholds',flush=True)
if __name__=='__main__':main()
